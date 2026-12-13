//! Deterministic, resumable frontiers for bounded curve-transfer searches.
//!
//! The types in this module separate three questions that must not be
//! conflated:
//!
//! 1. which finite parameter space was declared;
//! 2. which ordinals were actually evaluated; and
//! 3. what scientific disposition, if any, each completed evaluation had.
//!
//! A resource limit leaves an explicit pending frontier.  It can never be
//! serialized as a bounded mathematical miss.  Likewise, an implementation
//! error is unresolved work, not evidence that a cover or correspondence does
//! not exist.

use serde::{Deserialize, Serialize};
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

pub const SEARCH_PLAN_SCHEMA: &str = "curve-transfer-search-plan/v1";
pub const ATTEMPT_SCHEMA: &str = "curve-transfer-attempt/v1";
pub const SHARD_RESULT_SCHEMA: &str = "curve-transfer-shard-result/v1";
pub const FRONTIER_SCHEMA: &str = "curve-transfer-frontier/v1";
pub const SWEEP_RESULT_SCHEMA: &str = "curve-transfer-sweep-result/v3";
pub const CLAIM_BOUNDARY: &str = "A bounded empty result means only that no verified candidate was found in the exact declared finite parameter space; it is not a proof of nonexistence, universal coverage, subgroup preservation, solver existence, or computational advantage.";

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FrontierError {
    EmptyParameterSpace,
    InvalidIdentifier(&'static str),
    InvalidSha256 {
        field: String,
    },
    NonIntegerIdentityNumber,
    InvalidStopPolicy(&'static str),
    DuplicateParameter,
    NonCanonicalParameterOrder,
    SchemaMismatch {
        expected: &'static str,
        actual: String,
    },
    ParameterSetDigestMismatch,
    PlanUidMismatch,
    AttemptUidMismatch {
        ordinal: u64,
    },
    AttemptPlanMismatch {
        ordinal: u64,
    },
    AttemptParameterMismatch {
        ordinal: u64,
    },
    AttemptOrdinalOutOfRange {
        ordinal: u64,
    },
    DuplicateAttempt {
        ordinal: u64,
    },
    InvalidReasonCode,
    VerifiedConstructionMissingCandidate,
    InvalidInterval {
        start: u64,
        end: u64,
        cardinality: u64,
    },
    InvalidShard {
        index: u32,
        count: u32,
        cardinality: u64,
    },
    AttemptOutsideAssignment {
        ordinal: u64,
    },
    NonPrefixAttemptSequence {
        expected: u64,
        actual: u64,
    },
    IncompleteShardMarkedComplete,
    ExhaustedShardHasNoPendingWork,
    OverlappingAssignment {
        at: u64,
    },
    MissingAssignment {
        at: u64,
    },
    ResultUidMismatch,
    ResultSummaryMismatch,
    ArithmeticOverflow,
    Serialization(String),
}

impl fmt::Display for FrontierError {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyParameterSpace => write!(out, "search parameter space is empty"),
            Self::InvalidIdentifier(field) => write!(out, "invalid or empty identifier: {field}"),
            Self::InvalidSha256 { field } => write!(out, "invalid lowercase SHA-256 in {field}"),
            Self::NonIntegerIdentityNumber => {
                write!(
                    out,
                    "identity JSON accepts integers but not floating-point numbers"
                )
            }
            Self::InvalidStopPolicy(field) => write!(out, "invalid stop policy: {field}"),
            Self::DuplicateParameter => write!(out, "canonical parameter set contains a duplicate"),
            Self::NonCanonicalParameterOrder => {
                write!(out, "parameter set is not in canonical byte order")
            }
            Self::SchemaMismatch { expected, actual } => {
                write!(out, "schema mismatch: expected {expected}, got {actual}")
            }
            Self::ParameterSetDigestMismatch => write!(out, "parameter-set digest mismatch"),
            Self::PlanUidMismatch => write!(out, "search-plan UID mismatch"),
            Self::AttemptUidMismatch { ordinal } => {
                write!(out, "attempt UID mismatch at ordinal {ordinal}")
            }
            Self::AttemptPlanMismatch { ordinal } => {
                write!(out, "attempt plan mismatch at ordinal {ordinal}")
            }
            Self::AttemptParameterMismatch { ordinal } => {
                write!(out, "attempt parameter mismatch at ordinal {ordinal}")
            }
            Self::AttemptOrdinalOutOfRange { ordinal } => {
                write!(out, "attempt ordinal {ordinal} is outside the plan")
            }
            Self::DuplicateAttempt { ordinal } => {
                write!(out, "attempt ordinal {ordinal} occurs more than once")
            }
            Self::InvalidReasonCode => write!(out, "attempt reason code is invalid"),
            Self::VerifiedConstructionMissingCandidate => {
                write!(out, "verified construction has no candidate UID")
            }
            Self::InvalidInterval {
                start,
                end,
                cardinality,
            } => write!(
                out,
                "invalid half-open interval [{start},{end}) for cardinality {cardinality}"
            ),
            Self::InvalidShard {
                index,
                count,
                cardinality,
            } => write!(
                out,
                "invalid shard {index}/{count} for parameter cardinality {cardinality}"
            ),
            Self::AttemptOutsideAssignment { ordinal } => {
                write!(out, "attempt {ordinal} lies outside its shard assignment")
            }
            Self::NonPrefixAttemptSequence { expected, actual } => write!(
                out,
                "shard attempts are not a deterministic prefix: expected {expected}, got {actual}"
            ),
            Self::IncompleteShardMarkedComplete => {
                write!(out, "incomplete shard is marked complete")
            }
            Self::ExhaustedShardHasNoPendingWork => {
                write!(out, "budget-exhausted shard has no pending work")
            }
            Self::OverlappingAssignment { at } => {
                write!(out, "shard assignments overlap at ordinal {at}")
            }
            Self::MissingAssignment { at } => {
                write!(out, "shard assignments leave a gap at ordinal {at}")
            }
            Self::ResultUidMismatch => write!(out, "sweep-result UID mismatch"),
            Self::ResultSummaryMismatch => write!(out, "sweep-result summary mismatch"),
            Self::ArithmeticOverflow => write!(out, "frontier arithmetic overflow"),
            Self::Serialization(error) => write!(out, "canonical JSON failure: {error}"),
        }
    }
}

impl std::error::Error for FrontierError {}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SearchTargetIdentity {
    pub object_uid: String,
    pub representation_uid: String,
    pub declared_field_uid: String,
}

impl SearchTargetIdentity {
    fn validate(&self) -> Result<(), FrontierError> {
        require_identifier(&self.object_uid, "target.object_uid")?;
        require_identifier(&self.representation_uid, "target.representation_uid")?;
        require_identifier(&self.declared_field_uid, "target.declared_field_uid")
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProviderIdentity {
    pub provider_id: String,
    pub provider_version: String,
    pub semantic_source_sha256: String,
}

impl ProviderIdentity {
    fn validate(&self) -> Result<(), FrontierError> {
        require_identifier(&self.provider_id, "provider.provider_id")?;
        require_identifier(&self.provider_version, "provider.provider_version")?;
        require_sha256(
            &self.semantic_source_sha256,
            "provider.semantic_source_sha256",
        )
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StopPolicy {
    pub exhaustive: bool,
    pub max_attempts: Option<u64>,
    pub max_wall_ms: Option<u64>,
    pub max_cpu_ms: Option<u64>,
    pub max_memory_bytes: Option<u64>,
    pub max_output_bytes: Option<u64>,
}

impl Default for StopPolicy {
    fn default() -> Self {
        Self {
            exhaustive: true,
            max_attempts: None,
            max_wall_ms: None,
            max_cpu_ms: None,
            max_memory_bytes: None,
            max_output_bytes: None,
        }
    }
}

impl StopPolicy {
    pub fn validate(&self) -> Result<(), FrontierError> {
        if !self.exhaustive {
            return Err(FrontierError::InvalidStopPolicy("exhaustive"));
        }
        for (field, value) in [
            ("max_attempts", self.max_attempts),
            ("max_wall_ms", self.max_wall_ms),
            ("max_cpu_ms", self.max_cpu_ms),
            ("max_memory_bytes", self.max_memory_bytes),
            ("max_output_bytes", self.max_output_bytes),
        ] {
            if value == Some(0) {
                return Err(FrontierError::InvalidStopPolicy(field));
            }
        }
        Ok(())
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SearchPlan {
    pub schema_version: String,
    pub plan_uid: String,
    pub target: SearchTargetIdentity,
    pub provider: ProviderIdentity,
    /// Exact byte digests of every registry, graph, corpus, overlay, schema,
    /// dependency, or source input used to define the search.
    pub snapshot_sha256: BTreeMap<String, String>,
    pub parameter_set_sha256: String,
    /// Canonical parameters sorted by their compact canonical JSON bytes.
    pub parameters: Vec<Value>,
    pub stop_policy: StopPolicy,
}

#[derive(Serialize)]
struct PlanIdentityPreimage<'a> {
    schema_version: &'static str,
    target: &'a SearchTargetIdentity,
    provider: &'a ProviderIdentity,
    snapshot_sha256: &'a BTreeMap<String, String>,
    parameter_set_sha256: &'a str,
    parameter_count: u64,
    stop_policy: &'a StopPolicy,
}

impl SearchPlan {
    pub fn new(
        target: SearchTargetIdentity,
        provider: ProviderIdentity,
        snapshot_sha256: BTreeMap<String, String>,
        parameters: Vec<Value>,
        stop_policy: StopPolicy,
    ) -> Result<Self, FrontierError> {
        if parameters.is_empty() {
            return Err(FrontierError::EmptyParameterSpace);
        }
        target.validate()?;
        provider.validate()?;
        validate_snapshots(&snapshot_sha256)?;
        stop_policy.validate()?;

        let mut canonical: Vec<(Vec<u8>, Value)> = parameters
            .into_iter()
            .map(|parameter| {
                let parameter = canonicalize_identity_value(parameter)?;
                let bytes = serde_json::to_vec(&parameter)
                    .map_err(|error| FrontierError::Serialization(error.to_string()))?;
                Ok((bytes, parameter))
            })
            .collect::<Result<_, FrontierError>>()?;
        canonical.sort_by(|left, right| left.0.cmp(&right.0));
        if canonical.windows(2).any(|pair| pair[0].0 == pair[1].0) {
            return Err(FrontierError::DuplicateParameter);
        }
        let parameters: Vec<Value> = canonical
            .into_iter()
            .map(|(_, parameter)| parameter)
            .collect();
        let parameter_set_sha256 = digest_value(&Value::Array(parameters.clone()))?;
        let mut plan = Self {
            schema_version: SEARCH_PLAN_SCHEMA.to_owned(),
            plan_uid: String::new(),
            target,
            provider,
            snapshot_sha256,
            parameter_set_sha256,
            parameters,
            stop_policy,
        };
        plan.plan_uid = plan.expected_plan_uid()?;
        plan.validate()?;
        Ok(plan)
    }

    pub fn cardinality(&self) -> u64 {
        self.parameters.len() as u64
    }

    pub fn validate(&self) -> Result<(), FrontierError> {
        require_schema(&self.schema_version, SEARCH_PLAN_SCHEMA)?;
        self.target.validate()?;
        self.provider.validate()?;
        validate_snapshots(&self.snapshot_sha256)?;
        self.stop_policy.validate()?;
        if self.parameters.is_empty() {
            return Err(FrontierError::EmptyParameterSpace);
        }
        let mut previous: Option<Vec<u8>> = None;
        for parameter in &self.parameters {
            let canonical = canonicalize_identity_value(parameter.clone())?;
            if &canonical != parameter {
                return Err(FrontierError::NonCanonicalParameterOrder);
            }
            let bytes = serde_json::to_vec(&canonical)
                .map_err(|error| FrontierError::Serialization(error.to_string()))?;
            if previous.as_ref().is_some_and(|prior| prior >= &bytes) {
                return Err(if previous.as_ref() == Some(&bytes) {
                    FrontierError::DuplicateParameter
                } else {
                    FrontierError::NonCanonicalParameterOrder
                });
            }
            previous = Some(bytes);
        }
        require_sha256(&self.parameter_set_sha256, "parameter_set_sha256")?;
        if digest_value(&Value::Array(self.parameters.clone()))? != self.parameter_set_sha256 {
            return Err(FrontierError::ParameterSetDigestMismatch);
        }
        if self.expected_plan_uid()? != self.plan_uid {
            return Err(FrontierError::PlanUidMismatch);
        }
        Ok(())
    }

    fn expected_plan_uid(&self) -> Result<String, FrontierError> {
        let preimage = PlanIdentityPreimage {
            schema_version: SEARCH_PLAN_SCHEMA,
            target: &self.target,
            provider: &self.provider,
            snapshot_sha256: &self.snapshot_sha256,
            parameter_set_sha256: &self.parameter_set_sha256,
            parameter_count: self.cardinality(),
            stop_policy: &self.stop_policy,
        };
        Ok(format!(
            "urn:curve-transfer-search-plan:1:sha256:{}",
            digest_serializable(&preimage)?
        ))
    }

    pub fn parameter(&self, ordinal: u64) -> Result<&Value, FrontierError> {
        self.parameters
            .get(ordinal as usize)
            .ok_or(FrontierError::AttemptOrdinalOutOfRange { ordinal })
    }

    /// Deterministic balanced contiguous sharding.  Empty shards are rejected
    /// so every declared shard owns at least one parameter ordinal.
    pub fn shard_interval(
        &self,
        shard_index: u32,
        shard_count: u32,
    ) -> Result<HalfOpenInterval, FrontierError> {
        let cardinality = self.cardinality();
        if shard_count == 0 || shard_index >= shard_count || u64::from(shard_count) > cardinality {
            return Err(FrontierError::InvalidShard {
                index: shard_index,
                count: shard_count,
                cardinality,
            });
        }
        let start =
            (u128::from(cardinality) * u128::from(shard_index) / u128::from(shard_count)) as u64;
        let end = (u128::from(cardinality) * u128::from(shard_index + 1) / u128::from(shard_count))
            as u64;
        HalfOpenInterval::new(start, end, cardinality)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HalfOpenInterval {
    pub start: u64,
    pub end: u64,
}

impl HalfOpenInterval {
    pub fn new(start: u64, end: u64, cardinality: u64) -> Result<Self, FrontierError> {
        if start >= end || end > cardinality {
            return Err(FrontierError::InvalidInterval {
                start,
                end,
                cardinality,
            });
        }
        Ok(Self { start, end })
    }

    pub fn len(self) -> u64 {
        self.end - self.start
    }

    pub fn is_empty(self) -> bool {
        self.start == self.end
    }

    pub fn contains(self, ordinal: u64) -> bool {
        self.start <= ordinal && ordinal < self.end
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ScientificDisposition {
    VerifiedConstruction,
    GeometryOnly,
    CandidateFilterHit,
    /// This exact parameter was evaluated successfully and yielded no verified
    /// candidate. It is a bounded observation, never a nonexistence result.
    NoVerifiedCandidate,
    InvalidParameter,
    UnsupportedInput,
    DuplicateSemanticCandidate,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ResourceKind {
    AttemptCount,
    WallTimeMs,
    CpuTimeMs,
    MemoryBytes,
    OutputBytes,
    ProviderWorkUnits,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(
    tag = "execution_state",
    rename_all = "snake_case",
    deny_unknown_fields
)]
pub enum AttemptDisposition {
    Scientific {
        scientific_disposition: ScientificDisposition,
        reason_code: String,
    },
    ResourceExhausted {
        resource: ResourceKind,
        limit: u64,
        observed: u64,
        reason_code: String,
    },
    ImplementationError {
        reason_code: String,
    },
}

impl AttemptDisposition {
    fn validate(&self) -> Result<(), FrontierError> {
        let reason = match self {
            Self::Scientific { reason_code, .. }
            | Self::ResourceExhausted { reason_code, .. }
            | Self::ImplementationError { reason_code } => reason_code,
        };
        if !valid_reason_code(reason) {
            return Err(FrontierError::InvalidReasonCode);
        }
        Ok(())
    }

    fn count_key(&self) -> &'static str {
        match self {
            Self::Scientific {
                scientific_disposition: ScientificDisposition::VerifiedConstruction,
                ..
            } => "verified_construction",
            Self::Scientific {
                scientific_disposition: ScientificDisposition::GeometryOnly,
                ..
            } => "geometry_only",
            Self::Scientific {
                scientific_disposition: ScientificDisposition::CandidateFilterHit,
                ..
            } => "candidate_filter_hit",
            Self::Scientific {
                scientific_disposition: ScientificDisposition::NoVerifiedCandidate,
                ..
            } => "no_verified_candidate",
            Self::Scientific {
                scientific_disposition: ScientificDisposition::InvalidParameter,
                ..
            } => "invalid_parameter",
            Self::Scientific {
                scientific_disposition: ScientificDisposition::UnsupportedInput,
                ..
            } => "unsupported_input",
            Self::Scientific {
                scientific_disposition: ScientificDisposition::DuplicateSemanticCandidate,
                ..
            } => "duplicate_semantic_candidate",
            Self::ResourceExhausted { .. } => "resource_exhausted",
            Self::ImplementationError { .. } => "implementation_error",
        }
    }

    fn is_resolved(&self) -> bool {
        matches!(self, Self::Scientific { .. })
    }

    fn is_verified_construction(&self) -> bool {
        matches!(
            self,
            Self::Scientific {
                scientific_disposition: ScientificDisposition::VerifiedConstruction,
                ..
            }
        )
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AttemptRecord {
    pub schema_version: String,
    pub plan_uid: String,
    pub ordinal: u64,
    pub attempt_uid: String,
    pub parameter: Value,
    pub disposition: AttemptDisposition,
    pub candidate_uids: Vec<String>,
    /// Deterministic counters only. Wall/CPU/RSS measurements belong in a
    /// separate run receipt and never affect deterministic result identity.
    pub operation_counts: BTreeMap<String, u64>,
}

#[derive(Serialize)]
struct AttemptIdentityPreimage<'a> {
    schema_version: &'static str,
    plan_uid: &'a str,
    ordinal: u64,
    parameter: &'a Value,
    disposition: &'a AttemptDisposition,
    candidate_uids: &'a [String],
    operation_counts: &'a BTreeMap<String, u64>,
}

impl AttemptRecord {
    pub fn new(
        plan: &SearchPlan,
        ordinal: u64,
        disposition: AttemptDisposition,
        candidate_uids: Vec<String>,
        operation_counts: BTreeMap<String, u64>,
    ) -> Result<Self, FrontierError> {
        plan.validate()?;
        disposition.validate()?;
        let parameter = plan.parameter(ordinal)?.clone();
        let mut candidate_uids = candidate_uids;
        candidate_uids.sort();
        candidate_uids.dedup();
        if candidate_uids
            .iter()
            .any(|candidate| require_identifier(candidate, "candidate_uid").is_err())
        {
            return Err(FrontierError::InvalidIdentifier("candidate_uid"));
        }
        for key in operation_counts.keys() {
            require_identifier(key, "operation_counts key")?;
        }
        let mut attempt = Self {
            schema_version: ATTEMPT_SCHEMA.to_owned(),
            plan_uid: plan.plan_uid.clone(),
            ordinal,
            attempt_uid: String::new(),
            parameter,
            disposition,
            candidate_uids,
            operation_counts,
        };
        attempt.attempt_uid = attempt.expected_attempt_uid()?;
        attempt.validate_against_validated_plan(plan)?;
        Ok(attempt)
    }

    pub fn validate(&self, plan: &SearchPlan) -> Result<(), FrontierError> {
        plan.validate()?;
        self.validate_against_validated_plan(plan)
    }

    fn validate_against_validated_plan(&self, plan: &SearchPlan) -> Result<(), FrontierError> {
        require_schema(&self.schema_version, ATTEMPT_SCHEMA)?;
        if self.plan_uid != plan.plan_uid {
            return Err(FrontierError::AttemptPlanMismatch {
                ordinal: self.ordinal,
            });
        }
        let expected_parameter = plan.parameter(self.ordinal)?;
        if &self.parameter != expected_parameter {
            return Err(FrontierError::AttemptParameterMismatch {
                ordinal: self.ordinal,
            });
        }
        canonicalize_identity_value(self.parameter.clone())?;
        self.disposition.validate()?;
        if self
            .candidate_uids
            .windows(2)
            .any(|pair| pair[0] >= pair[1])
        {
            return Err(FrontierError::InvalidIdentifier("candidate_uids order"));
        }
        for candidate in &self.candidate_uids {
            require_identifier(candidate, "candidate_uid")?;
        }
        for key in self.operation_counts.keys() {
            require_identifier(key, "operation_counts key")?;
        }
        if self.disposition.is_verified_construction() && self.candidate_uids.is_empty() {
            return Err(FrontierError::VerifiedConstructionMissingCandidate);
        }
        if self.expected_attempt_uid()? != self.attempt_uid {
            return Err(FrontierError::AttemptUidMismatch {
                ordinal: self.ordinal,
            });
        }
        Ok(())
    }

    fn expected_attempt_uid(&self) -> Result<String, FrontierError> {
        let preimage = AttemptIdentityPreimage {
            schema_version: ATTEMPT_SCHEMA,
            plan_uid: &self.plan_uid,
            ordinal: self.ordinal,
            parameter: &self.parameter,
            disposition: &self.disposition,
            candidate_uids: &self.candidate_uids,
            operation_counts: &self.operation_counts,
        };
        Ok(format!(
            "urn:curve-transfer-attempt:1:sha256:{}",
            digest_serializable(&preimage)?
        ))
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "stop", rename_all = "snake_case", deny_unknown_fields)]
pub enum ShardStop {
    Complete,
    BudgetExhausted {
        resource: ResourceKind,
        limit: u64,
        observed: u64,
    },
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ShardResult {
    pub schema_version: String,
    pub plan_uid: String,
    pub assigned: HalfOpenInterval,
    pub attempts: Vec<AttemptRecord>,
    /// Execution metadata explaining why this assignment ended. It controls
    /// frontier completeness but is not scientific evidence and is omitted
    /// from the deterministic merged-result identity. Measured timings and
    /// resource evidence belong in a separately identified run receipt.
    pub stop: ShardStop,
}

impl ShardResult {
    pub fn for_shard(
        plan: &SearchPlan,
        shard_index: u32,
        shard_count: u32,
        attempts: Vec<AttemptRecord>,
        stop: ShardStop,
    ) -> Result<Self, FrontierError> {
        let assigned = plan.shard_interval(shard_index, shard_count)?;
        Self::for_interval(plan, assigned, attempts, stop)
    }

    /// Build the cumulative result for one assignment. To resume a partial
    /// shard, replace its prior result with a result for the same `assigned`
    /// interval whose attempt list extends the prior contiguous prefix. A
    /// continuation with an overlapping sub-interval is deliberately rejected
    /// at merge time, so no attempt can be silently counted twice.
    pub fn for_interval(
        plan: &SearchPlan,
        assigned: HalfOpenInterval,
        mut attempts: Vec<AttemptRecord>,
        stop: ShardStop,
    ) -> Result<Self, FrontierError> {
        HalfOpenInterval::new(assigned.start, assigned.end, plan.cardinality())?;
        attempts.sort_by_key(|attempt| attempt.ordinal);
        let result = Self {
            schema_version: SHARD_RESULT_SCHEMA.to_owned(),
            plan_uid: plan.plan_uid.clone(),
            assigned,
            attempts,
            stop,
        };
        result.validate(plan)?;
        Ok(result)
    }

    pub fn validate(&self, plan: &SearchPlan) -> Result<(), FrontierError> {
        plan.validate()?;
        self.validate_against_validated_plan(plan)
    }

    fn validate_against_validated_plan(&self, plan: &SearchPlan) -> Result<(), FrontierError> {
        require_schema(&self.schema_version, SHARD_RESULT_SCHEMA)?;
        if self.plan_uid != plan.plan_uid {
            return Err(FrontierError::PlanUidMismatch);
        }
        HalfOpenInterval::new(self.assigned.start, self.assigned.end, plan.cardinality())?;
        let mut expected = self.assigned.start;
        for attempt in &self.attempts {
            attempt.validate_against_validated_plan(plan)?;
            if !self.assigned.contains(attempt.ordinal) {
                return Err(FrontierError::AttemptOutsideAssignment {
                    ordinal: attempt.ordinal,
                });
            }
            if attempt.ordinal != expected {
                return Err(FrontierError::NonPrefixAttemptSequence {
                    expected,
                    actual: attempt.ordinal,
                });
            }
            expected = expected
                .checked_add(1)
                .ok_or(FrontierError::ArithmeticOverflow)?;
        }
        match self.stop {
            ShardStop::Complete if expected != self.assigned.end => {
                Err(FrontierError::IncompleteShardMarkedComplete)
            }
            ShardStop::BudgetExhausted { .. } if expected == self.assigned.end => {
                Err(FrontierError::ExhaustedShardHasNoPendingWork)
            }
            _ => Ok(()),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EnumerationState {
    Complete,
    CompleteWithUnresolvedAttempts,
    PartialBudgetExhausted,
    /// One or more parameter intervals had no shard assignment in the
    /// aggregation input. This is incomplete evidence, not resource evidence.
    PartialCoverage,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ScientificState {
    VerifiedCandidatesFound,
    NoVerifiedCandidateWithinBoundary,
    Inconclusive,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SearchFrontier {
    pub schema_version: String,
    pub plan_uid: String,
    pub parameter_count: u64,
    pub completed: Vec<HalfOpenInterval>,
    pub unresolved: Vec<HalfOpenInterval>,
    pub pending: Vec<HalfOpenInterval>,
    pub enumeration_state: EnumerationState,
    pub scientific_state: ScientificState,
}

impl SearchFrontier {
    /// Aggregate any non-overlapping subset of shard results. Unassigned
    /// intervals remain pending and are labelled `PartialCoverage`; callers
    /// need not fabricate budget-exhausted shards to inspect a live frontier.
    pub fn from_shards(plan: &SearchPlan, shards: &[ShardResult]) -> Result<Self, FrontierError> {
        let (attempts, has_assignment_gap) = collect_shard_attempts(plan, shards, false)?;
        let mut frontier = SweepResult::summarize(plan, attempts)?.frontier;
        if has_assignment_gap {
            frontier.enumeration_state = EnumerationState::PartialCoverage;
            if frontier.scientific_state != ScientificState::VerifiedCandidatesFound {
                frontier.scientific_state = ScientificState::Inconclusive;
            }
        }
        Ok(frontier)
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SweepResult {
    pub schema_version: String,
    pub result_uid: String,
    pub plan_uid: String,
    pub parameter_count: u64,
    pub attempts: Vec<AttemptRecord>,
    pub disposition_counts: BTreeMap<String, u64>,
    pub candidate_uids: Vec<String>,
    /// Candidate UIDs observed in more than one outer plan ordinal, mapped to
    /// every contributing ordinal. This is computed after merge so duplicate
    /// accounting is invariant under sharding.
    pub duplicate_candidate_occurrences: BTreeMap<String, Vec<u64>>,
    pub frontier: SearchFrontier,
    pub claim_boundary: String,
}

#[derive(Serialize)]
struct ResultIdentityPreimage<'a> {
    schema_version: &'static str,
    plan_uid: &'a str,
    parameter_count: u64,
    attempts: &'a [AttemptRecord],
    disposition_counts: &'a BTreeMap<String, u64>,
    candidate_uids: &'a [String],
    duplicate_candidate_occurrences: &'a BTreeMap<String, Vec<u64>>,
    frontier: &'a SearchFrontier,
    claim_boundary: &'static str,
}

impl SweepResult {
    pub fn merge(plan: &SearchPlan, shards: &[ShardResult]) -> Result<Self, FrontierError> {
        let (attempts, _) = collect_shard_attempts(plan, shards, true)?;
        Self::summarize(plan, attempts)
    }

    fn summarize(
        plan: &SearchPlan,
        mut attempts: Vec<AttemptRecord>,
    ) -> Result<Self, FrontierError> {
        attempts.sort_by_key(|attempt| attempt.ordinal);
        let mut by_ordinal = BTreeMap::new();
        for attempt in &attempts {
            attempt.validate_against_validated_plan(plan)?;
            if by_ordinal.insert(attempt.ordinal, attempt).is_some() {
                return Err(FrontierError::DuplicateAttempt {
                    ordinal: attempt.ordinal,
                });
            }
        }

        let mut completed = Vec::new();
        let mut unresolved = Vec::new();
        let mut pending = Vec::new();
        let mut disposition_counts = BTreeMap::new();
        let mut candidate_uids = BTreeSet::new();
        let mut candidate_occurrences: BTreeMap<String, Vec<u64>> = BTreeMap::new();
        let mut verified = false;
        for ordinal in 0..plan.cardinality() {
            match by_ordinal.get(&ordinal) {
                Some(attempt) if attempt.disposition.is_resolved() => {
                    completed.push(ordinal);
                    *disposition_counts
                        .entry(attempt.disposition.count_key().to_owned())
                        .or_insert(0) += 1;
                    verified |= attempt.disposition.is_verified_construction();
                    candidate_uids.extend(attempt.candidate_uids.iter().cloned());
                    for candidate in &attempt.candidate_uids {
                        candidate_occurrences
                            .entry(candidate.clone())
                            .or_default()
                            .push(ordinal);
                    }
                }
                Some(attempt) => {
                    unresolved.push(ordinal);
                    *disposition_counts
                        .entry(attempt.disposition.count_key().to_owned())
                        .or_insert(0) += 1;
                    candidate_uids.extend(attempt.candidate_uids.iter().cloned());
                    for candidate in &attempt.candidate_uids {
                        candidate_occurrences
                            .entry(candidate.clone())
                            .or_default()
                            .push(ordinal);
                    }
                }
                None => pending.push(ordinal),
            }
        }
        let completed = ordinals_to_intervals(&completed)?;
        let unresolved = ordinals_to_intervals(&unresolved)?;
        let pending = ordinals_to_intervals(&pending)?;
        let enumeration_state = if !pending.is_empty() {
            EnumerationState::PartialBudgetExhausted
        } else if !unresolved.is_empty() {
            EnumerationState::CompleteWithUnresolvedAttempts
        } else {
            EnumerationState::Complete
        };
        let scientific_state = if verified {
            ScientificState::VerifiedCandidatesFound
        } else if enumeration_state == EnumerationState::Complete {
            ScientificState::NoVerifiedCandidateWithinBoundary
        } else {
            ScientificState::Inconclusive
        };
        let frontier = SearchFrontier {
            schema_version: FRONTIER_SCHEMA.to_owned(),
            plan_uid: plan.plan_uid.clone(),
            parameter_count: plan.cardinality(),
            completed,
            unresolved,
            pending,
            enumeration_state,
            scientific_state,
        };
        let duplicate_candidate_occurrences = candidate_occurrences
            .into_iter()
            .filter(|(_, ordinals)| ordinals.len() > 1)
            .collect();
        let mut result = Self {
            schema_version: SWEEP_RESULT_SCHEMA.to_owned(),
            result_uid: String::new(),
            plan_uid: plan.plan_uid.clone(),
            parameter_count: plan.cardinality(),
            attempts,
            disposition_counts,
            candidate_uids: candidate_uids.into_iter().collect(),
            duplicate_candidate_occurrences,
            frontier,
            claim_boundary: CLAIM_BOUNDARY.to_owned(),
        };
        result.result_uid = result.expected_result_uid()?;
        Ok(result)
    }

    pub fn validate(&self, plan: &SearchPlan) -> Result<(), FrontierError> {
        plan.validate()?;
        require_schema(&self.schema_version, SWEEP_RESULT_SCHEMA)?;
        if self.plan_uid != plan.plan_uid || self.parameter_count != plan.cardinality() {
            return Err(FrontierError::PlanUidMismatch);
        }
        if self.claim_boundary != CLAIM_BOUNDARY {
            return Err(FrontierError::ResultSummaryMismatch);
        }
        let expected = Self::summarize(plan, self.attempts.clone())?;
        if self.attempts != expected.attempts
            || self.disposition_counts != expected.disposition_counts
            || self.candidate_uids != expected.candidate_uids
            || self.duplicate_candidate_occurrences != expected.duplicate_candidate_occurrences
            || self.frontier != expected.frontier
        {
            return Err(FrontierError::ResultSummaryMismatch);
        }
        if self.expected_result_uid()? != self.result_uid {
            return Err(FrontierError::ResultUidMismatch);
        }
        Ok(())
    }

    fn expected_result_uid(&self) -> Result<String, FrontierError> {
        let preimage = ResultIdentityPreimage {
            schema_version: SWEEP_RESULT_SCHEMA,
            plan_uid: &self.plan_uid,
            parameter_count: self.parameter_count,
            attempts: &self.attempts,
            disposition_counts: &self.disposition_counts,
            candidate_uids: &self.candidate_uids,
            duplicate_candidate_occurrences: &self.duplicate_candidate_occurrences,
            frontier: &self.frontier,
            claim_boundary: CLAIM_BOUNDARY,
        };
        Ok(format!(
            "urn:curve-transfer-sweep-result:3:sha256:{}",
            digest_serializable(&preimage)?
        ))
    }
}

fn collect_shard_attempts(
    plan: &SearchPlan,
    shards: &[ShardResult],
    require_full_assignment: bool,
) -> Result<(Vec<AttemptRecord>, bool), FrontierError> {
    plan.validate()?;
    let mut ordered: Vec<&ShardResult> = shards.iter().collect();
    ordered.sort_by_key(|shard| shard.assigned.start);
    let mut cursor = 0u64;
    let mut has_assignment_gap = false;
    let mut attempts = Vec::new();
    for shard in ordered {
        shard.validate_against_validated_plan(plan)?;
        if shard.assigned.start < cursor {
            return Err(FrontierError::OverlappingAssignment {
                at: shard.assigned.start,
            });
        }
        if shard.assigned.start > cursor {
            if require_full_assignment {
                return Err(FrontierError::MissingAssignment { at: cursor });
            }
            has_assignment_gap = true;
        }
        cursor = shard.assigned.end;
        attempts.extend(shard.attempts.iter().cloned());
    }
    if cursor != plan.cardinality() {
        if require_full_assignment {
            return Err(FrontierError::MissingAssignment { at: cursor });
        }
        has_assignment_gap = true;
    }
    Ok((attempts, has_assignment_gap))
}

/// Recursively sort object keys and reject floating-point or out-of-range
/// numeric identity material. Large field elements should be decimal strings.
pub fn canonicalize_identity_value(value: Value) -> Result<Value, FrontierError> {
    match value {
        Value::Null | Value::Bool(_) | Value::String(_) => Ok(value),
        Value::Number(number) => match (number.as_i64(), number.as_u64()) {
            (Some(integer), _) => Ok(Value::Number(integer.into())),
            (None, Some(integer)) => Ok(Value::Number(integer.into())),
            (None, None) => Err(FrontierError::NonIntegerIdentityNumber),
        },
        Value::Array(values) => values
            .into_iter()
            .map(canonicalize_identity_value)
            .collect::<Result<Vec<_>, _>>()
            .map(Value::Array),
        Value::Object(map) => {
            let mut entries: Vec<_> = map.into_iter().collect();
            entries.sort_by(|left, right| left.0.cmp(&right.0));
            let mut canonical = serde_json::Map::new();
            for (key, value) in entries {
                canonical.insert(key, canonicalize_identity_value(value)?);
            }
            Ok(Value::Object(canonical))
        }
    }
}

pub fn canonical_identity_bytes<T: Serialize>(value: &T) -> Result<Vec<u8>, FrontierError> {
    let value = serde_json::to_value(value)
        .map_err(|error| FrontierError::Serialization(error.to_string()))?;
    let value = canonicalize_identity_value(value)?;
    serde_json::to_vec(&value).map_err(|error| FrontierError::Serialization(error.to_string()))
}

fn digest_serializable<T: Serialize>(value: &T) -> Result<String, FrontierError> {
    Ok(hex::encode(Sha256::digest(canonical_identity_bytes(
        value,
    )?)))
}

fn digest_value(value: &Value) -> Result<String, FrontierError> {
    Ok(hex::encode(Sha256::digest(canonical_identity_bytes(
        value,
    )?)))
}

fn require_schema(actual: &str, expected: &'static str) -> Result<(), FrontierError> {
    if actual == expected {
        Ok(())
    } else {
        Err(FrontierError::SchemaMismatch {
            expected,
            actual: actual.to_owned(),
        })
    }
}

fn require_identifier(value: &str, field: &'static str) -> Result<(), FrontierError> {
    if value.is_empty() || value.chars().count() > 4096 || value.chars().any(char::is_whitespace) {
        Err(FrontierError::InvalidIdentifier(field))
    } else {
        Ok(())
    }
}

fn require_sha256(value: &str, field: impl Into<String>) -> Result<(), FrontierError> {
    if value.len() == 64
        && value
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
    {
        Ok(())
    } else {
        Err(FrontierError::InvalidSha256 {
            field: field.into(),
        })
    }
}

fn validate_snapshots(snapshots: &BTreeMap<String, String>) -> Result<(), FrontierError> {
    if snapshots.is_empty() {
        return Err(FrontierError::InvalidIdentifier("snapshot_sha256"));
    }
    for (name, digest) in snapshots {
        require_identifier(name, "snapshot name")?;
        require_sha256(digest, format!("snapshot_sha256.{name}"))?;
    }
    Ok(())
}

fn valid_reason_code(value: &str) -> bool {
    !value.is_empty()
        && value.bytes().all(|byte| {
            byte.is_ascii_lowercase() || byte.is_ascii_digit() || matches!(byte, b'_' | b'-' | b'.')
        })
}

fn ordinals_to_intervals(ordinals: &[u64]) -> Result<Vec<HalfOpenInterval>, FrontierError> {
    let Some(&first) = ordinals.first() else {
        return Ok(Vec::new());
    };
    let mut intervals = Vec::new();
    let mut start = first;
    let mut previous = first;
    for &ordinal in &ordinals[1..] {
        if ordinal
            == previous
                .checked_add(1)
                .ok_or(FrontierError::ArithmeticOverflow)?
        {
            previous = ordinal;
            continue;
        }
        intervals.push(HalfOpenInterval {
            start,
            end: previous
                .checked_add(1)
                .ok_or(FrontierError::ArithmeticOverflow)?,
        });
        start = ordinal;
        previous = ordinal;
    }
    intervals.push(HalfOpenInterval {
        start,
        end: previous
            .checked_add(1)
            .ok_or(FrontierError::ArithmeticOverflow)?,
    });
    Ok(intervals)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn digest(byte: char) -> String {
        std::iter::repeat_n(byte, 64).collect()
    }

    fn plan(parameter_count: u64) -> SearchPlan {
        let target = SearchTargetIdentity {
            object_uid: "urn:test:curve:1".to_owned(),
            representation_uid: "EC1TEST".to_owned(),
            declared_field_uid: "urn:test:field:1".to_owned(),
        };
        let provider = ProviderIdentity {
            provider_id: "test_provider".to_owned(),
            provider_version: "1".to_owned(),
            semantic_source_sha256: digest('a'),
        };
        let snapshots = BTreeMap::from([
            ("registry".to_owned(), digest('b')),
            ("cover_graph".to_owned(), digest('c')),
        ]);
        let parameters = (0..parameter_count)
            .map(|ordinal| json!({"coefficient": ordinal.to_string()}))
            .collect();
        SearchPlan::new(
            target,
            provider,
            snapshots,
            parameters,
            StopPolicy::default(),
        )
        .unwrap()
    }

    fn scientific_attempt(plan: &SearchPlan, ordinal: u64) -> AttemptRecord {
        AttemptRecord::new(
            plan,
            ordinal,
            AttemptDisposition::Scientific {
                scientific_disposition: if ordinal == 2 {
                    ScientificDisposition::VerifiedConstruction
                } else {
                    ScientificDisposition::InvalidParameter
                },
                reason_code: "fixture".to_owned(),
            },
            if ordinal == 2 {
                vec!["urn:test:candidate:2".to_owned()]
            } else {
                Vec::new()
            },
            BTreeMap::from([("provider_steps".to_owned(), ordinal + 1)]),
        )
        .unwrap()
    }

    #[test]
    fn monolithic_and_merged_shards_are_identical() {
        let plan = plan(6);
        let all: Vec<_> = (0..6)
            .map(|ordinal| scientific_attempt(&plan, ordinal))
            .collect();
        let monolithic = ShardResult::for_interval(
            &plan,
            HalfOpenInterval::new(0, 6, 6).unwrap(),
            all.clone(),
            ShardStop::Complete,
        )
        .unwrap();
        let first =
            ShardResult::for_shard(&plan, 0, 2, all[..3].to_vec(), ShardStop::Complete).unwrap();
        let second =
            ShardResult::for_shard(&plan, 1, 2, all[3..].to_vec(), ShardStop::Complete).unwrap();
        let one = SweepResult::merge(&plan, &[monolithic]).unwrap();
        let two = SweepResult::merge(&plan, &[second, first]).unwrap();
        assert_eq!(one, two);
        assert_eq!(one.frontier.enumeration_state, EnumerationState::Complete);
        assert_eq!(
            one.frontier.scientific_state,
            ScientificState::VerifiedCandidatesFound
        );
        one.validate(&plan).unwrap();
    }

    #[test]
    fn duplicate_candidates_are_accounted_after_merge_independently_of_sharding() {
        let plan = plan(4);
        let shared_candidate = "urn:test:candidate:shared".to_owned();
        let attempts = (0..4)
            .map(|ordinal| {
                AttemptRecord::new(
                    &plan,
                    ordinal,
                    AttemptDisposition::Scientific {
                        scientific_disposition: if ordinal < 2 {
                            ScientificDisposition::VerifiedConstruction
                        } else {
                            ScientificDisposition::InvalidParameter
                        },
                        reason_code: "duplicate_fixture".to_owned(),
                    },
                    if ordinal < 2 {
                        vec![shared_candidate.clone()]
                    } else {
                        Vec::new()
                    },
                    BTreeMap::from([("provider_steps".to_owned(), ordinal + 1)]),
                )
                .unwrap()
            })
            .collect::<Vec<_>>();
        let monolithic = ShardResult::for_interval(
            &plan,
            HalfOpenInterval::new(0, 4, 4).unwrap(),
            attempts.clone(),
            ShardStop::Complete,
        )
        .unwrap();
        let first =
            ShardResult::for_shard(&plan, 0, 2, attempts[..2].to_vec(), ShardStop::Complete)
                .unwrap();
        let second =
            ShardResult::for_shard(&plan, 1, 2, attempts[2..].to_vec(), ShardStop::Complete)
                .unwrap();

        let one = SweepResult::merge(&plan, &[monolithic]).unwrap();
        let two = SweepResult::merge(&plan, &[second, first]).unwrap();
        assert_eq!(one, two);
        assert_eq!(one.candidate_uids, vec![shared_candidate.clone()]);
        assert_eq!(
            one.duplicate_candidate_occurrences,
            BTreeMap::from([(shared_candidate, vec![0, 1])])
        );
        one.validate(&plan).unwrap();
    }

    #[test]
    fn merge_rejects_missing_and_overlapping_assignments() {
        let plan = plan(4);
        let first = ShardResult::for_interval(
            &plan,
            HalfOpenInterval::new(0, 2, 4).unwrap(),
            (0..2)
                .map(|ordinal| scientific_attempt(&plan, ordinal))
                .collect(),
            ShardStop::Complete,
        )
        .unwrap();
        assert_eq!(
            SweepResult::merge(&plan, std::slice::from_ref(&first)).unwrap_err(),
            FrontierError::MissingAssignment { at: 2 }
        );

        let overlapping = ShardResult::for_interval(
            &plan,
            HalfOpenInterval::new(1, 4, 4).unwrap(),
            (1..4)
                .map(|ordinal| scientific_attempt(&plan, ordinal))
                .collect(),
            ShardStop::Complete,
        )
        .unwrap();
        assert_eq!(
            SweepResult::merge(&plan, &[first, overlapping]).unwrap_err(),
            FrontierError::OverlappingAssignment { at: 1 }
        );

        let mut forged = ShardResult::for_interval(
            &plan,
            HalfOpenInterval::new(0, 4, 4).unwrap(),
            (0..4)
                .map(|ordinal| scientific_attempt(&plan, ordinal))
                .collect(),
            ShardStop::Complete,
        )
        .unwrap();
        forged.plan_uid.push('x');
        assert_eq!(
            SweepResult::merge(&plan, &[forged]).unwrap_err(),
            FrontierError::PlanUidMismatch
        );
    }

    #[test]
    fn budget_exhaustion_leaves_pending_frontier_not_bounded_miss() {
        let plan = plan(5);
        let shard = ShardResult::for_interval(
            &plan,
            HalfOpenInterval::new(0, 5, 5).unwrap(),
            (0..2)
                .map(|ordinal| scientific_attempt(&plan, ordinal))
                .collect(),
            ShardStop::BudgetExhausted {
                resource: ResourceKind::AttemptCount,
                limit: 2,
                observed: 2,
            },
        )
        .unwrap();
        let result = SweepResult::merge(&plan, &[shard]).unwrap();
        assert_eq!(
            result.frontier.enumeration_state,
            EnumerationState::PartialBudgetExhausted
        );
        assert_eq!(
            result.frontier.scientific_state,
            ScientificState::Inconclusive
        );
        assert_eq!(
            result.frontier.pending,
            vec![HalfOpenInterval { start: 2, end: 5 }]
        );
        assert_ne!(
            result.frontier.scientific_state,
            ScientificState::NoVerifiedCandidateWithinBoundary
        );
    }

    #[test]
    fn partial_frontier_marks_unassigned_intervals_without_fabricating_budget_stop() {
        let plan = plan(8);
        let shard = ShardResult::for_interval(
            &plan,
            HalfOpenInterval::new(3, 5, 8).unwrap(),
            (3..5)
                .map(|ordinal| scientific_attempt(&plan, ordinal))
                .collect(),
            ShardStop::Complete,
        )
        .unwrap();
        let frontier = SearchFrontier::from_shards(&plan, &[shard]).unwrap();
        assert_eq!(frontier.plan_uid, plan.plan_uid);
        assert_eq!(frontier.parameter_count, 8);
        assert_eq!(
            frontier.enumeration_state,
            EnumerationState::PartialCoverage
        );
        assert_eq!(frontier.scientific_state, ScientificState::Inconclusive);
        assert_eq!(
            frontier.pending,
            vec![
                HalfOpenInterval { start: 0, end: 3 },
                HalfOpenInterval { start: 5, end: 8 },
            ]
        );
    }

    #[test]
    fn canonical_json_key_order_does_not_change_plan_identity() {
        let base = plan(1);
        let mut reversed = serde_json::Map::new();
        reversed.insert("z".to_owned(), json!("last"));
        reversed.insert("a".to_owned(), json!("first"));
        let mut forward = serde_json::Map::new();
        forward.insert("a".to_owned(), json!("first"));
        forward.insert("z".to_owned(), json!("last"));
        let left = SearchPlan::new(
            base.target.clone(),
            base.provider.clone(),
            base.snapshot_sha256.clone(),
            vec![Value::Object(reversed)],
            base.stop_policy.clone(),
        )
        .unwrap();
        let right = SearchPlan::new(
            base.target,
            base.provider,
            base.snapshot_sha256,
            vec![Value::Object(forward)],
            base.stop_policy,
        )
        .unwrap();
        assert_eq!(left.plan_uid, right.plan_uid);
        assert_eq!(left.parameter_set_sha256, right.parameter_set_sha256);
    }

    #[test]
    fn snapshot_and_provider_changes_change_plan_identity() {
        let base = plan(2);
        let mut changed_snapshot = base.clone();
        changed_snapshot
            .snapshot_sha256
            .insert("registry".to_owned(), digest('d'));
        changed_snapshot.plan_uid = changed_snapshot.expected_plan_uid().unwrap();
        changed_snapshot.validate().unwrap();
        assert_ne!(base.plan_uid, changed_snapshot.plan_uid);

        let mut changed_provider = base.clone();
        changed_provider.provider.provider_version = "2".to_owned();
        changed_provider.plan_uid = changed_provider.expected_plan_uid().unwrap();
        changed_provider.validate().unwrap();
        assert_ne!(base.plan_uid, changed_provider.plan_uid);
    }

    #[test]
    fn stop_policy_matches_published_schema_contract() {
        let base = plan(2);
        let invalid_exhaustive = SearchPlan::new(
            base.target.clone(),
            base.provider.clone(),
            base.snapshot_sha256.clone(),
            base.parameters.clone(),
            StopPolicy {
                exhaustive: false,
                ..StopPolicy::default()
            },
        )
        .unwrap_err();
        assert_eq!(
            invalid_exhaustive,
            FrontierError::InvalidStopPolicy("exhaustive")
        );

        let invalid_zero = SearchPlan::new(
            base.target,
            base.provider,
            base.snapshot_sha256,
            base.parameters,
            StopPolicy {
                max_attempts: Some(0),
                ..StopPolicy::default()
            },
        )
        .unwrap_err();
        assert_eq!(
            invalid_zero,
            FrontierError::InvalidStopPolicy("max_attempts")
        );
    }

    #[test]
    fn forged_plan_uid_and_unresolved_attempt_fail_closed() {
        let plan = plan(3);
        let mut forged = scientific_attempt(&plan, 0);
        forged.plan_uid.push('x');
        assert!(matches!(
            forged.validate(&plan),
            Err(FrontierError::AttemptPlanMismatch { ordinal: 0 })
        ));

        let unresolved = AttemptRecord::new(
            &plan,
            0,
            AttemptDisposition::ImplementationError {
                reason_code: "provider_defect".to_owned(),
            },
            Vec::new(),
            BTreeMap::new(),
        )
        .unwrap();
        let rest = (1..3)
            .map(|ordinal| scientific_attempt(&plan, ordinal))
            .collect::<Vec<_>>();
        let mut attempts = vec![unresolved];
        attempts.extend(rest);
        let shard = ShardResult::for_interval(
            &plan,
            HalfOpenInterval::new(0, 3, 3).unwrap(),
            attempts,
            ShardStop::Complete,
        )
        .unwrap();
        let result = SweepResult::merge(&plan, &[shard]).unwrap();
        assert_eq!(
            result.frontier.enumeration_state,
            EnumerationState::CompleteWithUnresolvedAttempts
        );
    }

    #[test]
    fn attempt_uid_binds_disposition_candidates_and_cost_counters() {
        let plan = plan(1);
        let attempt = scientific_attempt(&plan, 0);

        let mut changed_disposition = attempt.clone();
        changed_disposition.disposition = AttemptDisposition::Scientific {
            scientific_disposition: ScientificDisposition::GeometryOnly,
            reason_code: "different_result".to_owned(),
        };
        assert_eq!(
            changed_disposition.validate(&plan).unwrap_err(),
            FrontierError::AttemptUidMismatch { ordinal: 0 }
        );

        let mut changed_candidates = attempt.clone();
        changed_candidates.candidate_uids = vec!["urn:test:candidate:0".to_owned()];
        assert_eq!(
            changed_candidates.validate(&plan).unwrap_err(),
            FrontierError::AttemptUidMismatch { ordinal: 0 }
        );

        let mut changed_cost = attempt;
        changed_cost
            .operation_counts
            .insert("provider_steps".to_owned(), 999);
        assert_eq!(
            changed_cost.validate(&plan).unwrap_err(),
            FrontierError::AttemptUidMismatch { ordinal: 0 }
        );
    }

    #[test]
    fn identity_rejects_floats_and_verified_attempts_require_candidate_uid() {
        assert_eq!(
            canonicalize_identity_value(json!({"coefficient": 1.5})).unwrap_err(),
            FrontierError::NonIntegerIdentityNumber
        );
        for noncanonical_integer in ["1.0", "1e0", "-0.0"] {
            let value = serde_json::from_str(noncanonical_integer).unwrap();
            assert_eq!(
                canonicalize_identity_value(value).unwrap_err(),
                FrontierError::NonIntegerIdentityNumber,
                "accepted noncanonical integer lexeme {noncanonical_integer}"
            );
        }

        let plan = plan(1);
        assert_eq!(
            AttemptRecord::new(
                &plan,
                0,
                AttemptDisposition::Scientific {
                    scientific_disposition: ScientificDisposition::VerifiedConstruction,
                    reason_code: "verified".to_owned(),
                },
                Vec::new(),
                BTreeMap::new(),
            )
            .unwrap_err(),
            FrontierError::VerifiedConstructionMissingCandidate
        );
    }
}

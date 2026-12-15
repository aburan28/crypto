//! Typed composition of certificate-backed curve transfers.
//!
//! A curve/Jacobian endpoint is not enough to identify a valid transport:
//! one Jacobian can contain complementary elliptic factors, and a norm to the
//! wrong factor can kill the subgroup carried by the path. This module keeps
//! the exact supplied object, field, representation and subgroup-carrier IDs
//! in the state threaded through every edge. It performs no curve arithmetic
//! and does not authenticate evidence references; callers must construct and
//! externally authenticate edges from replayed map certificates.

use num_bigint::{BigInt, BigUint, ToBigInt};
use num_integer::Integer;
use num_traits::{One, Signed, Zero};
use serde::{Deserialize, Deserializer, Serialize};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

pub const EDGE_SCHEMA: &str = "curve-transfer-edge/v1";
pub const STATE_SCHEMA: &str = "curve-transfer-subgroup-state/v1";
pub const EXECUTION_PATH_SCHEMA: &str = "curve-transfer-execution-path/v1";
pub const SEMANTIC_ROUTE_SCHEMA: &str = "curve-transfer-semantic-route/v1";
pub const COMPOSE_REQUEST_SCHEMA: &str = "curve-transfer-compose-request/v1";
pub const PATH_CERTIFICATE_SCHEMA: &str = "curve-transfer-path-certificate/v1";

/// Four-state evidence lattice. NotApplicable is not positive evidence.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ClaimStatus {
    Unknown,
    Supported,
    Refuted,
    NotApplicable,
}

impl ClaimStatus {
    /// Aggregate one obligation across all contributing edges.
    pub fn aggregate(statuses: impl IntoIterator<Item = ClaimStatus>) -> ClaimStatus {
        let mut saw_any = false;
        let mut saw_supported = false;
        let mut saw_unknown = false;
        for status in statuses {
            saw_any = true;
            match status {
                ClaimStatus::Refuted => return ClaimStatus::Refuted,
                ClaimStatus::Unknown => saw_unknown = true,
                ClaimStatus::Supported => saw_supported = true,
                ClaimStatus::NotApplicable => {}
            }
        }
        if saw_unknown || !saw_any {
            ClaimStatus::Unknown
        } else if saw_supported {
            ClaimStatus::Supported
        } else {
            ClaimStatus::NotApplicable
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Claim {
    pub status: ClaimStatus,
    pub scope: String,
    pub rationale: String,
    pub evidence_refs: Vec<String>,
}

impl Claim {
    pub fn supported(scope: impl Into<String>, rationale: impl Into<String>) -> Self {
        Self {
            status: ClaimStatus::Supported,
            scope: scope.into(),
            rationale: rationale.into(),
            evidence_refs: Vec::new(),
        }
    }

    pub fn unknown(scope: impl Into<String>, rationale: impl Into<String>) -> Self {
        Self {
            status: ClaimStatus::Unknown,
            scope: scope.into(),
            rationale: rationale.into(),
            evidence_refs: Vec::new(),
        }
    }

    pub fn refuted(scope: impl Into<String>, rationale: impl Into<String>) -> Self {
        Self {
            status: ClaimStatus::Refuted,
            scope: scope.into(),
            rationale: rationale.into(),
            evidence_refs: Vec::new(),
        }
    }

    pub fn not_applicable(scope: impl Into<String>, rationale: impl Into<String>) -> Self {
        Self {
            status: ClaimStatus::NotApplicable,
            scope: scope.into(),
            rationale: rationale.into(),
            evidence_refs: Vec::new(),
        }
    }

    pub fn validate(&self, field: &'static str) -> Result<(), ClosureError> {
        validate_nonempty_text(field, &self.scope).map_err(|_| ClosureError::InvalidClaim {
            field: field.to_owned(),
        })?;
        validate_nonempty_text(field, &self.rationale).map_err(|_| ClosureError::InvalidClaim {
            field: field.to_owned(),
        })?;
        validate_evidence_refs(field, &self.evidence_refs)?;
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ObjectKind {
    EllipticRepresentation,
    JacobianPicardDegreeZero,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InfinityConfiguration {
    NotApplicable,
    OneRationalPoint,
    TwoRationalPoints,
    Nonsplit,
    Unknown,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum ModelRef {
    Elliptic {
        ec1: String,
        curve_uid: String,
        model_sha256: String,
        icv1_slug: String,
    },
    Hyperelliptic {
        cover_uid: String,
        model_sha256: String,
    },
    PlaneQuartic {
        cover_uid: String,
        model_sha256: String,
    },
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ObjectNode {
    pub object_uid: String,
    pub kind: ObjectKind,
    pub dimension: u32,
    pub declared_field_uid: String,
    pub model_ref: ModelRef,
    pub infinity_configuration: InfinityConfiguration,
}

impl ObjectNode {
    pub fn validate(&self) -> Result<(), ClosureError> {
        if validate_identifier("object.object_uid", &self.object_uid).is_err()
            || validate_identifier("object.declared_field_uid", &self.declared_field_uid).is_err()
            || self.dimension == 0
        {
            return Err(ClosureError::InvalidObject {
                object_uid: self.object_uid.clone(),
            });
        }
        if matches!(self.kind, ObjectKind::EllipticRepresentation) && self.dimension != 1 {
            return Err(ClosureError::InvalidObject {
                object_uid: self.object_uid.clone(),
            });
        }
        match (&self.kind, &self.model_ref) {
            (
                ObjectKind::EllipticRepresentation,
                ModelRef::Elliptic {
                    ec1,
                    curve_uid,
                    model_sha256,
                    icv1_slug,
                },
            ) => {
                if validate_identifier("object.ec1", ec1).is_err()
                    || validate_identifier("object.curve_uid", curve_uid).is_err()
                    || validate_identifier("object.icv1_slug", icv1_slug).is_err()
                {
                    return Err(ClosureError::InvalidObject {
                        object_uid: self.object_uid.clone(),
                    });
                }
                validate_sha256("model_sha256", model_sha256)?;
            }
            (
                ObjectKind::JacobianPicardDegreeZero,
                ModelRef::Hyperelliptic {
                    cover_uid,
                    model_sha256,
                }
                | ModelRef::PlaneQuartic {
                    cover_uid,
                    model_sha256,
                },
            ) => {
                if validate_identifier("object.cover_uid", cover_uid).is_err() {
                    return Err(ClosureError::InvalidObject {
                        object_uid: self.object_uid.clone(),
                    });
                }
                validate_sha256("model_sha256", model_sha256)?;
            }
            _ => {
                return Err(ClosureError::InvalidObject {
                    object_uid: self.object_uid.clone(),
                })
            }
        }
        Ok(())
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SubgroupOrigin {
    pub ec1: String,
    pub curve_uid: String,
    pub annihilator_decimal: String,
    pub generator_witness_sha256: String,
    pub exact_order: Claim,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Witness {
    ExactCoordinates {
        sha256: String,
    },
    CertifiedSymbolicImage {
        sha256: String,
        evidence_refs: Vec<String>,
    },
    Unknown,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LineageStep {
    pub edge_uid: String,
    pub src_object_uid: String,
    pub dst_object_uid: String,
    pub input_carrier_uid: String,
    pub output_carrier_uid: String,
    pub scalar_factor_decimal: String,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SubgroupState {
    pub state_uid: String,
    pub origin: SubgroupOrigin,
    pub current_object_uid: String,
    pub current_field_uid: String,
    pub carrier_uid: String,
    pub scalar_mod_annihilator: String,
    pub witness: Witness,
    pub lineage: Vec<LineageStep>,
}

impl SubgroupState {
    pub fn validate(&self) -> Result<(), ClosureError> {
        let annihilator = parse_positive_decimal("annihilator", &self.origin.annihilator_decimal)?;
        let scalar = parse_decimal("state scalar", &self.scalar_mod_annihilator)?;
        if scalar >= annihilator
            || validate_identifier("state.state_uid", &self.state_uid).is_err()
            || validate_identifier("state.current_object_uid", &self.current_object_uid).is_err()
            || validate_identifier("state.current_field_uid", &self.current_field_uid).is_err()
            || validate_identifier("state.carrier_uid", &self.carrier_uid).is_err()
            || validate_identifier("state.origin.ec1", &self.origin.ec1).is_err()
            || validate_identifier("state.origin.curve_uid", &self.origin.curve_uid).is_err()
        {
            return Err(ClosureError::InvalidState {
                state_uid: self.state_uid.clone(),
            });
        }
        self.origin.exact_order.validate("origin.exact_order")?;
        validate_sha256(
            "generator_witness_sha256",
            &self.origin.generator_witness_sha256,
        )?;
        match &self.witness {
            Witness::ExactCoordinates { sha256 } => {
                validate_sha256("witness.sha256", sha256)?;
            }
            Witness::CertifiedSymbolicImage {
                sha256,
                evidence_refs,
            } => {
                validate_sha256("witness.sha256", sha256)?;
                validate_evidence_refs("witness.evidence_refs", evidence_refs)?;
            }
            Witness::Unknown => {}
        }
        for step in &self.lineage {
            parse_decimal("lineage scalar factor", &step.scalar_factor_decimal)?;
            if validate_identifier("lineage.edge_uid", &step.edge_uid).is_err()
                || validate_identifier("lineage.src_object_uid", &step.src_object_uid).is_err()
                || validate_identifier("lineage.dst_object_uid", &step.dst_object_uid).is_err()
                || validate_identifier("lineage.input_carrier_uid", &step.input_carrier_uid)
                    .is_err()
                || validate_identifier("lineage.output_carrier_uid", &step.output_carrier_uid)
                    .is_err()
            {
                return Err(ClosureError::InvalidState {
                    state_uid: self.state_uid.clone(),
                });
            }
        }
        let expected = derive_state_uid(self)?;
        if self.state_uid != expected {
            return Err(ClosureError::StateUidMismatch {
                supplied: self.state_uid.clone(),
                expected,
            });
        }
        Ok(())
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum DomainPredicate {
    ExactNamedSubgroup {
        ec1: String,
        curve_uid: String,
        annihilator_decimal: String,
    },
    ExactCarrier {
        carrier_uid: String,
    },
    ImageOfEdge {
        edge_uid: String,
    },
    ExactState {
        state_uid: String,
    },
    AnyValidClass,
}

impl DomainPredicate {
    pub fn validate(&self) -> Result<(), ClosureError> {
        match self {
            DomainPredicate::ExactNamedSubgroup {
                ec1,
                curve_uid,
                annihilator_decimal,
            } => {
                parse_positive_decimal("domain annihilator", annihilator_decimal)?;
                if validate_identifier("domain.ec1", ec1).is_err()
                    || validate_identifier("domain.curve_uid", curve_uid).is_err()
                {
                    return Err(ClosureError::InvalidDomainPredicate);
                }
            }
            DomainPredicate::ExactCarrier { carrier_uid } => {
                if validate_identifier("domain.carrier_uid", carrier_uid).is_err() {
                    return Err(ClosureError::InvalidDomainPredicate);
                }
            }
            DomainPredicate::ImageOfEdge { edge_uid } => {
                if validate_identifier("domain.uid", edge_uid).is_err() {
                    return Err(ClosureError::InvalidDomainPredicate);
                }
            }
            DomainPredicate::ExactState { state_uid } => {
                if validate_content_uid(
                    "domain.state_uid",
                    "urn:curve-transfer-subgroup-state:1:sha256:",
                    state_uid,
                )
                .is_err()
                {
                    return Err(ClosureError::InvalidDomainPredicate);
                }
            }
            DomainPredicate::AnyValidClass => {}
        }
        Ok(())
    }

    pub fn accepts(&self, state: &SubgroupState) -> bool {
        match self {
            DomainPredicate::ExactNamedSubgroup {
                ec1,
                curve_uid,
                annihilator_decimal,
            } => {
                state.origin.ec1 == *ec1
                    && state.origin.curve_uid == *curve_uid
                    && state.origin.annihilator_decimal == *annihilator_decimal
            }
            DomainPredicate::ExactCarrier { carrier_uid } => state.carrier_uid == *carrier_uid,
            DomainPredicate::ImageOfEdge { edge_uid } => state
                .lineage
                .last()
                .is_some_and(|step| step.edge_uid == *edge_uid),
            DomainPredicate::ExactState { state_uid } => state.state_uid == *state_uid,
            DomainPredicate::AnyValidClass => true,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum TransportEffect {
    PreserveScalar {
        destination_carrier_uid: String,
    },
    MultiplyScalar {
        factor_decimal: String,
        destination_carrier_uid: String,
    },
    Zero,
    Unknown,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SubgroupTransport {
    pub input: DomainPredicate,
    pub effect: TransportEffect,
    pub image_nonzero: Claim,
    pub image_annihilation: Claim,
    pub exact_order: Claim,
    pub witness_sha256: Option<String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EdgeKind {
    CoverPullback,
    CoverPushforward,
    SameFieldIsomorphism,
    FieldIsomorphism,
    Isogeny,
    Correspondence,
    AdjointCorrespondence,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RecoveryLaw {
    pub recovery_edge_uid: String,
    pub multiplier_decimal: String,
    pub scope: DomainPredicate,
    pub identity: Claim,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CostClaim {
    pub phase: String,
    pub workload: String,
    pub unit: String,
    pub value_decimal: String,
    pub status: ClaimStatus,
    pub evidence_refs: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TypedEdge {
    pub edge_uid: String,
    pub construction_uid: String,
    pub map_artifact_uid: String,
    pub kind: EdgeKind,
    pub src_object_uid: String,
    pub dst_object_uid: String,
    pub src_field_uid: String,
    pub dst_field_uid: String,
    pub map_degree_decimal: String,
    pub execution_domain: DomainPredicate,
    pub subgroup_transport: SubgroupTransport,
    pub recovery: Option<RecoveryLaw>,
    pub obligations: BTreeMap<String, Claim>,
    pub costs: Vec<CostClaim>,
}

#[derive(Serialize)]
struct EdgeIdentityPreimage<'a> {
    schema_version: &'static str,
    map_artifact_uid: &'a str,
    construction_uid: &'a str,
    kind: &'a EdgeKind,
    src_object_uid: &'a str,
    dst_object_uid: &'a str,
    src_field_uid: &'a str,
    dst_field_uid: &'a str,
    map_degree_decimal: &'a str,
    execution_domain: &'a DomainPredicate,
    subgroup_transport: &'a SubgroupTransport,
    recovery: &'a Option<RecoveryLaw>,
}

impl TypedEdge {
    pub fn derived_uid(&self) -> Result<String, ClosureError> {
        stable_uid(
            "urn:curve-transfer-edge:1:sha256:",
            &EdgeIdentityPreimage {
                schema_version: EDGE_SCHEMA,
                map_artifact_uid: &self.map_artifact_uid,
                construction_uid: &self.construction_uid,
                kind: &self.kind,
                src_object_uid: &self.src_object_uid,
                dst_object_uid: &self.dst_object_uid,
                src_field_uid: &self.src_field_uid,
                dst_field_uid: &self.dst_field_uid,
                map_degree_decimal: &self.map_degree_decimal,
                execution_domain: &self.execution_domain,
                subgroup_transport: &self.subgroup_transport,
                recovery: &self.recovery,
            },
        )
    }

    pub fn validate(&self) -> Result<(), ClosureError> {
        parse_positive_decimal("map degree", &self.map_degree_decimal)?;
        self.execution_domain.validate()?;
        self.subgroup_transport.input.validate()?;
        if validate_identifier("edge.src_object_uid", &self.src_object_uid).is_err()
            || validate_identifier("edge.dst_object_uid", &self.dst_object_uid).is_err()
            || validate_identifier("edge.src_field_uid", &self.src_field_uid).is_err()
            || validate_identifier("edge.dst_field_uid", &self.dst_field_uid).is_err()
            || validate_identifier("edge.map_artifact_uid", &self.map_artifact_uid).is_err()
            || validate_identifier("edge.construction_uid", &self.construction_uid).is_err()
        {
            return Err(ClosureError::InvalidEdge {
                edge_uid: self.edge_uid.clone(),
            });
        }
        for (field, claim) in [
            (
                "subgroup_transport.image_nonzero",
                &self.subgroup_transport.image_nonzero,
            ),
            (
                "subgroup_transport.image_annihilation",
                &self.subgroup_transport.image_annihilation,
            ),
            (
                "subgroup_transport.exact_order",
                &self.subgroup_transport.exact_order,
            ),
        ] {
            claim.validate(field)?;
        }
        if let Some(witness) = &self.subgroup_transport.witness_sha256 {
            validate_sha256("subgroup_transport.witness_sha256", witness)?;
        }
        match &self.subgroup_transport.effect {
            TransportEffect::PreserveScalar {
                destination_carrier_uid,
            } => {
                if validate_identifier("transport.destination_carrier_uid", destination_carrier_uid)
                    .is_err()
                {
                    return Err(ClosureError::InvalidEdge {
                        edge_uid: self.edge_uid.clone(),
                    });
                }
            }
            TransportEffect::MultiplyScalar {
                factor_decimal,
                destination_carrier_uid,
            } => {
                parse_positive_decimal("transport scalar factor", factor_decimal)?;
                if validate_identifier("transport.destination_carrier_uid", destination_carrier_uid)
                    .is_err()
                {
                    return Err(ClosureError::InvalidEdge {
                        edge_uid: self.edge_uid.clone(),
                    });
                }
            }
            TransportEffect::Zero | TransportEffect::Unknown => {}
        }
        if let Some(recovery) = &self.recovery {
            parse_decimal("recovery multiplier", &recovery.multiplier_decimal)?;
            recovery.scope.validate()?;
            recovery.identity.validate("recovery.identity")?;
            if validate_identifier("recovery.recovery_edge_uid", &recovery.recovery_edge_uid)
                .is_err()
            {
                return Err(ClosureError::InvalidEdge {
                    edge_uid: self.edge_uid.clone(),
                });
            }
        }
        for (name, claim) in &self.obligations {
            if validate_identifier("edge.obligation", name).is_err() {
                return Err(ClosureError::InvalidEdge {
                    edge_uid: self.edge_uid.clone(),
                });
            }
            claim.validate("edge.obligations")?;
        }
        for cost in &self.costs {
            if validate_identifier("cost.phase", &cost.phase).is_err()
                || validate_nonempty_text("cost.workload", &cost.workload).is_err()
                || validate_nonempty_text("cost.unit", &cost.unit).is_err()
            {
                return Err(ClosureError::InvalidEdge {
                    edge_uid: self.edge_uid.clone(),
                });
            }
            parse_decimal("cost value", &cost.value_decimal)?;
            validate_evidence_refs("cost.evidence_refs", &cost.evidence_refs)?;
        }
        let expected = self.derived_uid()?;
        if self.edge_uid == expected {
            Ok(())
        } else {
            Err(ClosureError::EdgeUidMismatch {
                supplied: self.edge_uid.clone(),
                expected,
            })
        }
    }

    pub fn is_supported_degree_one_wrapper(&self) -> bool {
        const REQUIRED: [&str; 4] = [
            "existence",
            "explicit_construction",
            "map_correctness",
            "subgroup_preservation",
        ];
        matches!(
            self.kind,
            EdgeKind::SameFieldIsomorphism | EdgeKind::FieldIsomorphism
        ) && parse_positive_decimal("map degree", &self.map_degree_decimal)
            .is_ok_and(|degree| degree.is_one())
            && (self.kind != EdgeKind::SameFieldIsomorphism
                || self.src_field_uid == self.dst_field_uid)
            && REQUIRED.iter().all(|name| {
                self.obligations
                    .get(*name)
                    .is_some_and(|claim| claim.status == ClaimStatus::Supported)
            })
            && self.obligations.values().all(|claim| {
                matches!(
                    claim.status,
                    ClaimStatus::Supported | ClaimStatus::NotApplicable
                )
            })
            && self.subgroup_transport.image_nonzero.status == ClaimStatus::Supported
            && self.subgroup_transport.image_annihilation.status == ClaimStatus::Supported
            && self.subgroup_transport.exact_order.status == ClaimStatus::Supported
            && matches!(
                &self.subgroup_transport.effect,
                TransportEffect::PreserveScalar { .. }
            )
            && self.recovery.as_ref().is_some_and(|recovery| {
                recovery.multiplier_decimal == "1"
                    && recovery.identity.status == ClaimStatus::Supported
            })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ComposeMode {
    SupportedOnly,
    Candidate,
}

/// Complete replay input for one ordered composition. Semantic equivalences
/// are supplied as full verified wrapper edges, never as caller-chosen labels.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ComposeRequest {
    pub schema_version: String,
    pub start_state: SubgroupState,
    pub edges: Vec<TypedEdge>,
    pub mode: ComposeMode,
    #[serde(deserialize_with = "deserialize_unique_string_set")]
    pub required_obligations: BTreeSet<String>,
    pub semantic_wrappers: Vec<TypedEdge>,
}

fn deserialize_unique_string_set<'de, D>(deserializer: D) -> Result<BTreeSet<String>, D::Error>
where
    D: Deserializer<'de>,
{
    let values = Vec::<String>::deserialize(deserializer)?;
    let expected_len = values.len();
    let values = values.into_iter().collect::<BTreeSet<_>>();
    if values.len() != expected_len {
        return Err(serde::de::Error::custom(
            "set-valued arrays must not contain duplicates",
        ));
    }
    Ok(values)
}

impl ComposeRequest {
    pub fn new(
        start_state: SubgroupState,
        edges: Vec<TypedEdge>,
        mode: ComposeMode,
        required_obligations: BTreeSet<String>,
        semantic_wrappers: Vec<TypedEdge>,
    ) -> Self {
        Self {
            schema_version: COMPOSE_REQUEST_SCHEMA.to_owned(),
            start_state,
            edges,
            mode,
            required_obligations,
            semantic_wrappers,
        }
    }

    /// Return the canonical replay form. Wrapper order has no semantics and is
    /// sorted by its content-bound edge UID.
    pub fn normalized(&self) -> Result<Self, ClosureError> {
        if self.schema_version != COMPOSE_REQUEST_SCHEMA {
            return Err(ClosureError::UnsupportedSchema {
                supplied: self.schema_version.clone(),
                expected: COMPOSE_REQUEST_SCHEMA.to_owned(),
            });
        }
        let mut normalized = self.clone();
        normalized
            .semantic_wrappers
            .sort_by(|left, right| left.edge_uid.cmp(&right.edge_uid));
        if normalized
            .semantic_wrappers
            .windows(2)
            .any(|pair| pair[0].edge_uid == pair[1].edge_uid)
        {
            return Err(ClosureError::DuplicateSemanticWrapper);
        }
        normalized.validate()?;
        Ok(normalized)
    }

    pub fn validate(&self) -> Result<(), ClosureError> {
        if self.schema_version != COMPOSE_REQUEST_SCHEMA {
            return Err(ClosureError::UnsupportedSchema {
                supplied: self.schema_version.clone(),
                expected: COMPOSE_REQUEST_SCHEMA.to_owned(),
            });
        }
        if self.edges.is_empty() {
            return Err(ClosureError::EmptyPath);
        }
        self.start_state.validate()?;
        for edge in &self.edges {
            edge.validate()?;
        }
        if self
            .required_obligations
            .iter()
            .any(|name| validate_identifier("required_obligation", name).is_err())
        {
            return Err(ClosureError::InvalidRequiredObligation);
        }
        SemanticIdentityContext::from_verified_wrappers(&self.semantic_wrappers)?;
        Ok(())
    }

    pub fn request_uid(&self) -> Result<String, ClosureError> {
        let normalized = self.normalized()?;
        stable_uid("urn:curve-transfer-compose-request:1:sha256:", &normalized)
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct JunctionCheck {
    pub edge_uid: String,
    pub object_matches: bool,
    pub field_matches: bool,
    pub execution_domain_accepts: bool,
    pub subgroup_domain_accepts: bool,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PathCertificate {
    pub schema_version: String,
    pub certificate_uid: String,
    pub request_uid: String,
    pub request: ComposeRequest,
    pub execution_path_uid: String,
    pub semantic_route_uid: String,
    pub start_state: SubgroupState,
    pub end_state: SubgroupState,
    pub forward_edge_uids: Vec<String>,
    /// Recovery edges in the order in which they must be applied.
    pub recovery_edge_uids: Vec<String>,
    pub direct_scalar_mod_annihilator: String,
    pub recovery_multiplier_mod_annihilator: Option<String>,
    pub recovery_inverse_mod_annihilator: Option<String>,
    pub recovery_status: ClaimStatus,
    pub junction_checks: Vec<JunctionCheck>,
    pub obligations: BTreeMap<String, ClaimStatus>,
    pub open_obligations: Vec<String>,
    pub costs: Vec<CostClaim>,
    pub claim_boundary: String,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct SemanticIdentityContext {
    /// Exact object UID -> verified degree-one isomorphism component UID.
    object_components: BTreeMap<String, String>,
}

impl SemanticIdentityContext {
    pub fn from_verified_wrappers(wrappers: &[TypedEdge]) -> Result<Self, ClosureError> {
        let mut context = Self::default();
        for wrapper in wrappers {
            wrapper.validate()?;
            if !wrapper.is_supported_degree_one_wrapper() {
                return Err(ClosureError::UnverifiedSemanticWrapper {
                    edge_uid: wrapper.edge_uid.clone(),
                });
            }
            let left = context
                .object_components
                .get(&wrapper.src_object_uid)
                .cloned()
                .unwrap_or_else(|| wrapper.src_object_uid.clone());
            let right = context
                .object_components
                .get(&wrapper.dst_object_uid)
                .cloned()
                .unwrap_or_else(|| wrapper.dst_object_uid.clone());
            let canonical = if left <= right {
                left.clone()
            } else {
                right.clone()
            };
            for component in context.object_components.values_mut() {
                if *component == left || *component == right {
                    *component = canonical.clone();
                }
            }
            context
                .object_components
                .insert(wrapper.src_object_uid.clone(), canonical.clone());
            context
                .object_components
                .insert(wrapper.dst_object_uid.clone(), canonical);
        }
        Ok(context)
    }

    pub fn component_uid<'a>(&'a self, object_uid: &'a str) -> &'a str {
        self.canonical_object(object_uid)
    }

    fn canonical_object<'a>(&'a self, uid: &'a str) -> &'a str {
        self.object_components
            .get(uid)
            .map(String::as_str)
            .unwrap_or(uid)
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "code", rename_all = "snake_case")]
pub enum ClosureError {
    InvalidText {
        field: String,
    },
    DuplicateEvidenceReference {
        field: String,
        value: String,
    },
    InvalidDecimal {
        field: String,
        value: String,
    },
    InvalidSha256 {
        field: String,
        value: String,
    },
    InvalidClaim {
        field: String,
    },
    InvalidDomainPredicate,
    InvalidObject {
        object_uid: String,
    },
    InvalidState {
        state_uid: String,
    },
    InvalidEdge {
        edge_uid: String,
    },
    StateUidMismatch {
        supplied: String,
        expected: String,
    },
    EdgeUidMismatch {
        supplied: String,
        expected: String,
    },
    UnsupportedSchema {
        supplied: String,
        expected: String,
    },
    DuplicateSemanticWrapper,
    InvalidRequiredObligation,
    UnverifiedSemanticWrapper {
        edge_uid: String,
    },
    EmptyPath,
    ObjectMismatch {
        edge_uid: String,
        expected: String,
        actual: String,
    },
    FieldMismatch {
        edge_uid: String,
        expected: String,
        actual: String,
    },
    ExecutionDomainRejected {
        edge_uid: String,
    },
    SubgroupDomainRejected {
        edge_uid: String,
    },
    RefutedTransport {
        edge_uid: String,
        obligation: String,
    },
    UnknownTransport {
        edge_uid: String,
    },
    ZeroTransport {
        edge_uid: String,
    },
    RecoveryScopeRejected {
        edge_uid: String,
    },
    RequestUidMismatch {
        supplied: String,
        expected: String,
    },
    ExecutionPathUidMismatch {
        supplied: String,
        expected: String,
    },
    CertificateUidMismatch {
        supplied: String,
        expected: String,
    },
    InvalidCertificate {
        reason: String,
    },
    CanonicalJson {
        reason: String,
    },
}

impl fmt::Display for ClosureError {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidText { field } => write!(out, "invalid string at {field}"),
            Self::DuplicateEvidenceReference { field, value } => {
                write!(out, "duplicate evidence reference at {field}: {value}")
            }
            Self::InvalidDecimal { field, value } => {
                write!(out, "{field} is not a canonical decimal: {value}")
            }
            Self::InvalidSha256 { field, value } => {
                write!(out, "{field} is not a lowercase SHA-256 digest: {value}")
            }
            Self::InvalidClaim { field } => write!(out, "invalid claim at {field}"),
            Self::InvalidDomainPredicate => write!(out, "invalid domain predicate"),
            Self::InvalidObject { object_uid } => write!(out, "invalid object {object_uid}"),
            Self::InvalidState { state_uid } => write!(out, "invalid state {state_uid}"),
            Self::InvalidEdge { edge_uid } => write!(out, "invalid edge {edge_uid}"),
            Self::StateUidMismatch { supplied, expected } => {
                write!(
                    out,
                    "state UID mismatch: supplied {supplied}, expected {expected}"
                )
            }
            Self::EdgeUidMismatch { supplied, expected } => {
                write!(
                    out,
                    "edge UID mismatch: supplied {supplied}, expected {expected}"
                )
            }
            Self::UnsupportedSchema { supplied, expected } => {
                write!(out, "unsupported schema {supplied}; expected {expected}")
            }
            Self::DuplicateSemanticWrapper => {
                write!(out, "semantic wrapper edge UIDs must be unique")
            }
            Self::InvalidRequiredObligation => {
                write!(out, "required obligation names must be nonempty")
            }
            Self::UnverifiedSemanticWrapper { edge_uid } => {
                write!(
                    out,
                    "edge {edge_uid} is not a fully supported invertible wrapper"
                )
            }
            Self::EmptyPath => write!(out, "a composed transfer path must contain an edge"),
            Self::ObjectMismatch {
                edge_uid,
                expected,
                actual,
            } => write!(
                out,
                "edge {edge_uid} source object mismatch: expected {expected}, got {actual}"
            ),
            Self::FieldMismatch {
                edge_uid,
                expected,
                actual,
            } => write!(
                out,
                "edge {edge_uid} source field mismatch: expected {expected}, got {actual}"
            ),
            Self::ExecutionDomainRejected { edge_uid } => {
                write!(out, "edge {edge_uid} execution domain rejected the state")
            }
            Self::SubgroupDomainRejected { edge_uid } => {
                write!(
                    out,
                    "edge {edge_uid} subgroup carrier/domain rejected the state"
                )
            }
            Self::RefutedTransport {
                edge_uid,
                obligation,
            } => write!(
                out,
                "edge {edge_uid} refutes required transport claim {obligation}"
            ),
            Self::UnknownTransport { edge_uid } => {
                write!(out, "edge {edge_uid} has unresolved subgroup transport")
            }
            Self::ZeroTransport { edge_uid } => {
                write!(out, "edge {edge_uid} kills the carried subgroup")
            }
            Self::RecoveryScopeRejected { edge_uid } => {
                write!(
                    out,
                    "edge {edge_uid} recovery law does not cover its input state"
                )
            }
            Self::RequestUidMismatch { supplied, expected } => write!(
                out,
                "compose request UID mismatch: supplied {supplied}, expected {expected}"
            ),
            Self::ExecutionPathUidMismatch { supplied, expected } => write!(
                out,
                "execution path UID mismatch: supplied {supplied}, expected {expected}"
            ),
            Self::CertificateUidMismatch { supplied, expected } => write!(
                out,
                "path certificate UID mismatch: supplied {supplied}, expected {expected}"
            ),
            Self::InvalidCertificate { reason } => {
                write!(out, "invalid path certificate: {reason}")
            }
            Self::CanonicalJson { reason } => write!(out, "canonical JSON failure: {reason}"),
        }
    }
}

impl std::error::Error for ClosureError {}

/// Compose an exact ordered path. The graph search itself belongs in the
/// caller; this routine is the fail-closed certificate kernel.
pub fn compose_request(request: &ComposeRequest) -> Result<PathCertificate, ClosureError> {
    compose_path(request)
}

pub fn compose_path(request: &ComposeRequest) -> Result<PathCertificate, ClosureError> {
    let request = request.normalized()?;
    let start = &request.start_state;
    let edges = &request.edges;
    let mode = request.mode;
    let semantic_context =
        SemanticIdentityContext::from_verified_wrappers(&request.semantic_wrappers)?;
    if mode == ComposeMode::SupportedOnly
        && start.origin.exact_order.status != ClaimStatus::Supported
    {
        return Err(ClosureError::UnknownTransport {
            edge_uid: edges
                .first()
                .map(|edge| edge.edge_uid.clone())
                .unwrap_or_default(),
        });
    }
    let annihilator = parse_positive_decimal("annihilator", &start.origin.annihilator_decimal)?;
    let mut state = start.clone();
    let mut scalar = parse_decimal("state scalar", &state.scalar_mod_annihilator)? % &annihilator;
    let mut junction_checks = Vec::with_capacity(edges.len());
    let mut recovery_steps: Vec<(String, BigUint, ClaimStatus)> = Vec::new();
    let mut costs = Vec::new();

    for edge in edges {
        edge.validate()?;
        let object_matches = state.current_object_uid == edge.src_object_uid;
        let field_matches = state.current_field_uid == edge.src_field_uid;
        let execution_domain_accepts = edge.execution_domain.accepts(&state);
        let subgroup_domain_accepts = edge.subgroup_transport.input.accepts(&state);
        junction_checks.push(JunctionCheck {
            edge_uid: edge.edge_uid.clone(),
            object_matches,
            field_matches,
            execution_domain_accepts,
            subgroup_domain_accepts,
        });
        if !object_matches {
            return Err(ClosureError::ObjectMismatch {
                edge_uid: edge.edge_uid.clone(),
                expected: edge.src_object_uid.clone(),
                actual: state.current_object_uid,
            });
        }
        if !field_matches {
            return Err(ClosureError::FieldMismatch {
                edge_uid: edge.edge_uid.clone(),
                expected: edge.src_field_uid.clone(),
                actual: state.current_field_uid,
            });
        }
        if !execution_domain_accepts {
            return Err(ClosureError::ExecutionDomainRejected {
                edge_uid: edge.edge_uid.clone(),
            });
        }
        if !subgroup_domain_accepts {
            return Err(ClosureError::SubgroupDomainRejected {
                edge_uid: edge.edge_uid.clone(),
            });
        }

        for (obligation, claim) in [
            ("image_nonzero", &edge.subgroup_transport.image_nonzero),
            (
                "image_annihilation",
                &edge.subgroup_transport.image_annihilation,
            ),
            ("exact_order", &edge.subgroup_transport.exact_order),
        ] {
            match claim.status {
                ClaimStatus::Refuted => {
                    return Err(ClosureError::RefutedTransport {
                        edge_uid: edge.edge_uid.clone(),
                        obligation: obligation.to_owned(),
                    })
                }
                ClaimStatus::Unknown | ClaimStatus::NotApplicable
                    if mode == ComposeMode::SupportedOnly =>
                {
                    return Err(ClosureError::UnknownTransport {
                        edge_uid: edge.edge_uid.clone(),
                    })
                }
                _ => {}
            }
        }

        let input_carrier_uid = state.carrier_uid.clone();
        let (destination_carrier_uid, scalar_factor) = match &edge.subgroup_transport.effect {
            TransportEffect::PreserveScalar {
                destination_carrier_uid,
            } => (destination_carrier_uid.clone(), BigUint::one()),
            TransportEffect::MultiplyScalar {
                factor_decimal,
                destination_carrier_uid,
            } => (
                destination_carrier_uid.clone(),
                parse_positive_decimal("transport scalar factor", factor_decimal)?,
            ),
            TransportEffect::Zero => {
                return Err(ClosureError::ZeroTransport {
                    edge_uid: edge.edge_uid.clone(),
                })
            }
            TransportEffect::Unknown if mode == ComposeMode::SupportedOnly => {
                return Err(ClosureError::UnknownTransport {
                    edge_uid: edge.edge_uid.clone(),
                })
            }
            TransportEffect::Unknown => (format!("unknown:{}", edge.edge_uid), BigUint::one()),
        };
        let next_scalar = (&scalar * &scalar_factor) % &annihilator;
        if edge.subgroup_transport.exact_order.status == ClaimStatus::Supported
            && next_scalar.gcd(&annihilator) != BigUint::one()
        {
            return Err(ClosureError::RefutedTransport {
                edge_uid: edge.edge_uid.clone(),
                obligation: "exact_order_scalar_coprimality".to_owned(),
            });
        }
        if edge.subgroup_transport.image_nonzero.status == ClaimStatus::Supported
            && next_scalar.is_zero()
        {
            return Err(ClosureError::RefutedTransport {
                edge_uid: edge.edge_uid.clone(),
                obligation: "image_nonzero_scalar_effect".to_owned(),
            });
        }
        scalar = next_scalar;

        if let Some(recovery) = &edge.recovery {
            if !recovery.scope.accepts(&state) {
                return Err(ClosureError::RecoveryScopeRejected {
                    edge_uid: edge.edge_uid.clone(),
                });
            }
            let multiplier = parse_decimal("recovery multiplier", &recovery.multiplier_decimal)?;
            recovery_steps.push((
                recovery.recovery_edge_uid.clone(),
                multiplier,
                ClaimStatus::aggregate([
                    recovery.identity.status,
                    edge.subgroup_transport.exact_order.status,
                ]),
            ));
        }

        state.current_object_uid = edge.dst_object_uid.clone();
        state.current_field_uid = edge.dst_field_uid.clone();
        state.carrier_uid = destination_carrier_uid.clone();
        state.scalar_mod_annihilator = scalar.to_str_radix(10);
        state.witness = edge
            .subgroup_transport
            .witness_sha256
            .as_ref()
            .map(|sha256| Witness::CertifiedSymbolicImage {
                sha256: sha256.clone(),
                evidence_refs: Vec::new(),
            })
            .unwrap_or(Witness::Unknown);
        state.lineage.push(LineageStep {
            edge_uid: edge.edge_uid.clone(),
            src_object_uid: edge.src_object_uid.clone(),
            dst_object_uid: edge.dst_object_uid.clone(),
            input_carrier_uid,
            output_carrier_uid: destination_carrier_uid,
            scalar_factor_decimal: scalar_factor.to_str_radix(10),
        });
        state.state_uid = derive_state_uid(&state)?;
        costs.extend(edge.costs.clone());
    }

    let mut obligations = aggregate_obligations(edges, &request.required_obligations);
    if mode == ComposeMode::SupportedOnly
        && obligations.values().any(|status| {
            *status != ClaimStatus::Supported && *status != ClaimStatus::NotApplicable
        })
    {
        let edge_uid = edges
            .last()
            .map(|edge| edge.edge_uid.clone())
            .unwrap_or_default();
        return Err(ClosureError::UnknownTransport { edge_uid });
    }
    let source_order_status = start.origin.exact_order.status;
    let all_recovery_supported = source_order_status == ClaimStatus::Supported
        && recovery_steps.len() == edges.len()
        && recovery_steps
            .iter()
            .all(|(_, _, status)| *status == ClaimStatus::Supported);
    let recovery_multiplier = if recovery_steps.len() == edges.len() {
        Some(
            recovery_steps
                .iter()
                .fold(BigUint::one(), |product, (_, multiplier, _)| {
                    (product * multiplier) % &annihilator
                }),
        )
    } else {
        None
    };
    let recovery_inverse = recovery_multiplier
        .as_ref()
        .filter(|_| all_recovery_supported)
        .and_then(|multiplier| mod_inverse(multiplier, &annihilator));
    let recovery_status = match (&recovery_multiplier, &recovery_inverse) {
        (Some(_), Some(_)) if all_recovery_supported => ClaimStatus::Supported,
        (Some(multiplier), None)
            if all_recovery_supported && multiplier.gcd(&annihilator) != BigUint::one() =>
        {
            ClaimStatus::Unknown
        }
        _ if source_order_status == ClaimStatus::Refuted
            || recovery_steps
                .iter()
                .any(|(_, _, status)| *status == ClaimStatus::Refuted) =>
        {
            ClaimStatus::Refuted
        }
        _ => ClaimStatus::Unknown,
    };
    obligations.insert("core.origin_exact_order".to_owned(), source_order_status);
    obligations.insert(
        "core.image_nonzero".to_owned(),
        ClaimStatus::aggregate(
            edges
                .iter()
                .map(|edge| edge.subgroup_transport.image_nonzero.status),
        ),
    );
    obligations.insert(
        "core.image_annihilation".to_owned(),
        ClaimStatus::aggregate(
            edges
                .iter()
                .map(|edge| edge.subgroup_transport.image_annihilation.status),
        ),
    );
    obligations.insert(
        "core.image_exact_order".to_owned(),
        ClaimStatus::aggregate(
            edges
                .iter()
                .map(|edge| edge.subgroup_transport.exact_order.status),
        ),
    );
    obligations.insert("core.recovery".to_owned(), recovery_status);
    let open_obligations = obligations
        .iter()
        .filter(|(_, status)| matches!(**status, ClaimStatus::Unknown | ClaimStatus::Refuted))
        .map(|(name, _)| name.clone())
        .collect();

    let forward_edge_uids: Vec<String> = edges.iter().map(|edge| edge.edge_uid.clone()).collect();
    let execution_path_uid = execution_path_uid(start, &forward_edge_uids)?;
    let semantic_route_uid = semantic_route_uid(start, edges, &semantic_context)?;
    let mut recovery_edge_uids: Vec<String> = recovery_steps
        .iter()
        .map(|(edge_uid, _, _)| edge_uid.clone())
        .collect();
    recovery_edge_uids.reverse();

    let request_uid = request.request_uid()?;
    let start_state = start.clone();
    let mut certificate = PathCertificate {
        schema_version: PATH_CERTIFICATE_SCHEMA.to_owned(),
        certificate_uid: String::new(),
        request_uid,
        request,
        execution_path_uid,
        semantic_route_uid,
        start_state,
        end_state: state,
        forward_edge_uids,
        recovery_edge_uids,
        direct_scalar_mod_annihilator: scalar.to_str_radix(10),
        recovery_multiplier_mod_annihilator: recovery_multiplier
            .map(|value| value.to_str_radix(10)),
        recovery_inverse_mod_annihilator: recovery_inverse
            .map(|value| value.to_str_radix(10)),
        recovery_status,
        junction_checks,
        obligations,
        open_obligations,
        costs,
        claim_boundary: "structural replay of caller-supplied typed path claims only; arithmetic and evidence references are not authenticated here; no coverage, solver, nonexistence, or computational-advantage inference".to_owned(),
    };
    certificate.certificate_uid = derive_certificate_uid(&certificate)?;
    Ok(certificate)
}

impl PathCertificate {
    /// Replay the embedded normalized request and require byte-semantic
    /// equality with the deterministic result.
    pub fn validate(&self) -> Result<(), ClosureError> {
        if self.schema_version != PATH_CERTIFICATE_SCHEMA {
            return Err(ClosureError::UnsupportedSchema {
                supplied: self.schema_version.clone(),
                expected: PATH_CERTIFICATE_SCHEMA.to_owned(),
            });
        }
        let normalized = self.request.normalized()?;
        if normalized != self.request {
            return Err(ClosureError::InvalidCertificate {
                reason: "embedded compose request is not normalized".to_owned(),
            });
        }
        let expected_request_uid = normalized.request_uid()?;
        if self.request_uid != expected_request_uid {
            return Err(ClosureError::RequestUidMismatch {
                supplied: self.request_uid.clone(),
                expected: expected_request_uid,
            });
        }
        let expected_execution_uid = execution_path_uid(
            &self.request.start_state,
            &self
                .request
                .edges
                .iter()
                .map(|edge| edge.edge_uid.clone())
                .collect::<Vec<_>>(),
        )?;
        if self.execution_path_uid != expected_execution_uid {
            return Err(ClosureError::ExecutionPathUidMismatch {
                supplied: self.execution_path_uid.clone(),
                expected: expected_execution_uid,
            });
        }
        let expected_certificate_uid = derive_certificate_uid(self)?;
        if self.certificate_uid != expected_certificate_uid {
            return Err(ClosureError::CertificateUidMismatch {
                supplied: self.certificate_uid.clone(),
                expected: expected_certificate_uid,
            });
        }
        let replayed = compose_request(&self.request)?;
        if *self != replayed {
            return Err(ClosureError::InvalidCertificate {
                reason: "certificate differs from deterministic request replay".to_owned(),
            });
        }
        Ok(())
    }
}

pub fn verify_path_certificate(certificate: &PathCertificate) -> Result<(), ClosureError> {
    certificate.validate()
}

pub fn derive_certificate_uid(certificate: &PathCertificate) -> Result<String, ClosureError> {
    let mut value =
        serde_json::to_value(certificate).map_err(|error| ClosureError::CanonicalJson {
            reason: error.to_string(),
        })?;
    let object = value
        .as_object_mut()
        .ok_or_else(|| ClosureError::CanonicalJson {
            reason: "path certificate did not serialize as an object".to_owned(),
        })?;
    object.remove("certificate_uid");
    stable_uid("urn:curve-transfer-path-certificate:1:sha256:", &value)
}

pub fn aggregate_obligations(
    edges: &[TypedEdge],
    required: &BTreeSet<String>,
) -> BTreeMap<String, ClaimStatus> {
    let mut names = required.clone();
    for edge in edges {
        names.extend(edge.obligations.keys().cloned());
    }
    names
        .into_iter()
        .map(|name| {
            let statuses = edges
                .iter()
                .map(|edge| {
                    edge.obligations
                        .get(&name)
                        .map(|claim| claim.status)
                        .unwrap_or(ClaimStatus::Unknown)
                })
                .collect::<Vec<_>>();
            (name, ClaimStatus::aggregate(statuses))
        })
        .collect()
}

pub fn derive_state_uid(state: &SubgroupState) -> Result<String, ClosureError> {
    #[derive(Serialize)]
    struct StateIdentity<'a> {
        schema_version: &'static str,
        origin: &'a SubgroupOrigin,
        current_object_uid: &'a str,
        current_field_uid: &'a str,
        carrier_uid: &'a str,
        scalar_mod_annihilator: &'a str,
        witness: &'a Witness,
        lineage: &'a [LineageStep],
    }
    stable_uid(
        "urn:curve-transfer-subgroup-state:1:sha256:",
        &StateIdentity {
            schema_version: STATE_SCHEMA,
            origin: &state.origin,
            current_object_uid: &state.current_object_uid,
            current_field_uid: &state.current_field_uid,
            carrier_uid: &state.carrier_uid,
            scalar_mod_annihilator: &state.scalar_mod_annihilator,
            witness: &state.witness,
            lineage: &state.lineage,
        },
    )
}

pub fn execution_path_uid(
    start: &SubgroupState,
    edge_uids: &[String],
) -> Result<String, ClosureError> {
    #[derive(Serialize)]
    struct ExecutionIdentity<'a> {
        schema_version: &'static str,
        start_state_uid: &'a str,
        edge_uids: &'a [String],
    }
    stable_uid(
        "urn:curve-transfer-execution-path:1:sha256:",
        &ExecutionIdentity {
            schema_version: EXECUTION_PATH_SCHEMA,
            start_state_uid: &start.state_uid,
            edge_uids,
        },
    )
}

pub fn semantic_route_uid(
    start: &SubgroupState,
    edges: &[TypedEdge],
    context: &SemanticIdentityContext,
) -> Result<String, ClosureError> {
    #[derive(Serialize)]
    struct SemanticIdentity<'a> {
        schema_version: &'static str,
        origin_ec1: &'a str,
        origin_curve_uid: &'a str,
        annihilator_decimal: &'a str,
        start_object_component: &'a str,
        end_object_component: &'a str,
        constructions: Vec<&'a str>,
    }
    let constructions = edges
        .iter()
        .filter(|edge| !edge.is_supported_degree_one_wrapper())
        .map(|edge| edge.construction_uid.as_str())
        .collect();
    let end_object = edges
        .last()
        .map(|edge| edge.dst_object_uid.as_str())
        .unwrap_or(start.current_object_uid.as_str());
    stable_uid(
        "urn:curve-transfer-semantic-route:1:sha256:",
        &SemanticIdentity {
            schema_version: SEMANTIC_ROUTE_SCHEMA,
            origin_ec1: &start.origin.ec1,
            origin_curve_uid: &start.origin.curve_uid,
            annihilator_decimal: &start.origin.annihilator_decimal,
            start_object_component: context.canonical_object(&start.current_object_uid),
            end_object_component: context.canonical_object(end_object),
            constructions,
        },
    )
}

fn parse_decimal(field: &'static str, value: &str) -> Result<BigUint, ClosureError> {
    if value.is_empty()
        || (value.len() > 1 && value.starts_with('0'))
        || !value.bytes().all(|byte| byte.is_ascii_digit())
    {
        return Err(ClosureError::InvalidDecimal {
            field: field.to_owned(),
            value: value.to_owned(),
        });
    }
    BigUint::parse_bytes(value.as_bytes(), 10).ok_or_else(|| ClosureError::InvalidDecimal {
        field: field.to_owned(),
        value: value.to_owned(),
    })
}

fn parse_positive_decimal(field: &'static str, value: &str) -> Result<BigUint, ClosureError> {
    let parsed = parse_decimal(field, value)?;
    if parsed.is_zero() {
        return Err(ClosureError::InvalidDecimal {
            field: field.to_owned(),
            value: value.to_owned(),
        });
    }
    Ok(parsed)
}

fn validate_sha256(field: &'static str, value: &str) -> Result<(), ClosureError> {
    if value.len() != 64
        || !value
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
    {
        return Err(ClosureError::InvalidSha256 {
            field: field.to_owned(),
            value: value.to_owned(),
        });
    }
    Ok(())
}

const MAX_SCHEMA_TEXT_CHARS: usize = 4096;

fn validate_nonempty_text(field: &'static str, value: &str) -> Result<(), ClosureError> {
    if value.is_empty() || value.chars().count() > MAX_SCHEMA_TEXT_CHARS {
        Err(ClosureError::InvalidText {
            field: field.to_owned(),
        })
    } else {
        Ok(())
    }
}

fn validate_identifier(field: &'static str, value: &str) -> Result<(), ClosureError> {
    validate_nonempty_text(field, value)?;
    if value.chars().any(char::is_whitespace) {
        Err(ClosureError::InvalidText {
            field: field.to_owned(),
        })
    } else {
        Ok(())
    }
}

fn validate_evidence_refs(field: &'static str, values: &[String]) -> Result<(), ClosureError> {
    let mut seen = BTreeSet::new();
    for value in values {
        validate_nonempty_text(field, value)?;
        if !seen.insert(value.as_str()) {
            return Err(ClosureError::DuplicateEvidenceReference {
                field: field.to_owned(),
                value: value.clone(),
            });
        }
    }
    Ok(())
}

fn validate_content_uid(
    field: &'static str,
    prefix: &'static str,
    value: &str,
) -> Result<(), ClosureError> {
    let digest = value
        .strip_prefix(prefix)
        .ok_or_else(|| ClosureError::InvalidText {
            field: field.to_owned(),
        })?;
    validate_sha256(field, digest)
}

fn mod_inverse(value: &BigUint, modulus: &BigUint) -> Option<BigUint> {
    if modulus.is_zero() {
        return None;
    }
    let mut old_r = modulus.to_bigint()?;
    let mut r = (value % modulus).to_bigint()?;
    let mut old_t = BigInt::zero();
    let mut t = BigInt::one();
    while !r.is_zero() {
        let quotient = &old_r / &r;
        let next_r = &old_r - &quotient * &r;
        old_r = r;
        r = next_r;
        let next_t = &old_t - quotient * &t;
        old_t = t;
        t = next_t;
    }
    if old_r != BigInt::one() {
        return None;
    }
    let modulus_i = modulus.to_bigint()?;
    let mut inverse = old_t % &modulus_i;
    if inverse.is_negative() {
        inverse += modulus_i;
    }
    inverse.to_biguint()
}

pub fn stable_uid<T: Serialize>(prefix: &str, value: &T) -> Result<String, ClosureError> {
    let value = serde_json::to_value(value).map_err(|error| ClosureError::CanonicalJson {
        reason: error.to_string(),
    })?;
    let mut bytes = Vec::new();
    write_canonical_json(&value, &mut bytes)?;
    Ok(format!("{prefix}{}", hex::encode(Sha256::digest(bytes))))
}

fn write_canonical_json(
    value: &serde_json::Value,
    output: &mut Vec<u8>,
) -> Result<(), ClosureError> {
    match value {
        serde_json::Value::Null => output.extend_from_slice(b"null"),
        serde_json::Value::Bool(value) => {
            output.extend_from_slice(if *value { b"true" } else { b"false" })
        }
        serde_json::Value::Number(value) => {
            let representation = value.to_string();
            if representation
                .bytes()
                .any(|byte| matches!(byte, b'.' | b'e' | b'E'))
            {
                return Err(ClosureError::CanonicalJson {
                    reason: "floating-point numbers are forbidden in identities".to_owned(),
                });
            }
            output.extend_from_slice(representation.as_bytes());
        }
        serde_json::Value::String(value) => output.extend_from_slice(
            serde_json::to_string(value)
                .map_err(|error| ClosureError::CanonicalJson {
                    reason: error.to_string(),
                })?
                .as_bytes(),
        ),
        serde_json::Value::Array(values) => {
            output.push(b'[');
            for (index, item) in values.iter().enumerate() {
                if index > 0 {
                    output.push(b',');
                }
                write_canonical_json(item, output)?;
            }
            output.push(b']');
        }
        serde_json::Value::Object(values) => {
            output.push(b'{');
            let mut entries: Vec<_> = values.iter().collect();
            entries.sort_unstable_by(|left, right| left.0.cmp(right.0));
            for (index, (key, item)) in entries.into_iter().enumerate() {
                if index > 0 {
                    output.push(b',');
                }
                output.extend_from_slice(
                    serde_json::to_string(key)
                        .map_err(|error| ClosureError::CanonicalJson {
                            reason: error.to_string(),
                        })?
                        .as_bytes(),
                );
                output.push(b':');
                write_canonical_json(item, output)?;
            }
            output.push(b'}');
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn supported() -> Claim {
        Claim::supported("fixture", "checked fixture")
    }

    fn state() -> SubgroupState {
        let mut state = SubgroupState {
            state_uid: String::new(),
            origin: SubgroupOrigin {
                ec1: "EC1-test".to_owned(),
                curve_uid: "curve-test".to_owned(),
                annihilator_decimal: "29".to_owned(),
                generator_witness_sha256: "11".repeat(32),
                exact_order: supported(),
            },
            current_object_uid: "E0".to_owned(),
            current_field_uid: "F0".to_owned(),
            carrier_uid: "carrier:E0".to_owned(),
            scalar_mod_annihilator: "1".to_owned(),
            witness: Witness::ExactCoordinates {
                sha256: "22".repeat(32),
            },
            lineage: Vec::new(),
        };
        state.state_uid = derive_state_uid(&state).unwrap();
        state
    }

    fn edge(
        label: &str,
        src: &str,
        dst: &str,
        field: &str,
        input: DomainPredicate,
        output_carrier: &str,
        recovery_multiplier: Option<u32>,
    ) -> TypedEdge {
        let mut obligations = BTreeMap::new();
        obligations.insert("snapshot_integrity".to_owned(), supported());
        obligations.insert("executable_map".to_owned(), supported());
        let mut edge = TypedEdge {
            edge_uid: String::new(),
            construction_uid: format!("construction:{label}"),
            map_artifact_uid: format!("map:{label}"),
            kind: EdgeKind::Correspondence,
            src_object_uid: src.to_owned(),
            dst_object_uid: dst.to_owned(),
            src_field_uid: field.to_owned(),
            dst_field_uid: field.to_owned(),
            map_degree_decimal: recovery_multiplier.unwrap_or(1).to_string(),
            execution_domain: input.clone(),
            subgroup_transport: SubgroupTransport {
                input,
                effect: TransportEffect::PreserveScalar {
                    destination_carrier_uid: output_carrier.to_owned(),
                },
                image_nonzero: supported(),
                image_annihilation: supported(),
                exact_order: supported(),
                witness_sha256: Some("33".repeat(32)),
            },
            recovery: recovery_multiplier.map(|multiplier| RecoveryLaw {
                recovery_edge_uid: format!("recovery:{label}"),
                multiplier_decimal: multiplier.to_string(),
                scope: DomainPredicate::AnyValidClass,
                identity: supported(),
            }),
            obligations,
            costs: Vec::new(),
        };
        edge.edge_uid = edge.derived_uid().unwrap();
        edge
    }

    #[test]
    fn degree_two_then_three_recovery_has_reverse_order_and_inverse_five() {
        let start = state();
        let first = edge(
            "two",
            "E0",
            "J1",
            "F0",
            DomainPredicate::ExactCarrier {
                carrier_uid: "carrier:E0".to_owned(),
            },
            "image:two",
            Some(2),
        );
        let second = edge(
            "three",
            "J1",
            "J2",
            "F0",
            DomainPredicate::ExactCarrier {
                carrier_uid: "image:two".to_owned(),
            },
            "image:three",
            Some(3),
        );
        let request = ComposeRequest::new(
            start,
            vec![first, second],
            ComposeMode::SupportedOnly,
            BTreeSet::from(["snapshot_integrity".to_owned(), "executable_map".to_owned()]),
            Vec::new(),
        );
        let certificate = compose_path(&request).unwrap();
        assert_eq!(
            certificate.recovery_multiplier_mod_annihilator.as_deref(),
            Some("6")
        );
        assert_eq!(
            certificate.recovery_inverse_mod_annihilator.as_deref(),
            Some("5")
        );
        assert_eq!(certificate.recovery_status, ClaimStatus::Supported);
        assert_eq!(
            certificate.recovery_edge_uids,
            ["recovery:three", "recovery:two"]
        );
        certificate.validate().unwrap();
        assert_ne!(certificate.certificate_uid, certificate.execution_path_uid);
        assert_ne!(certificate.certificate_uid, certificate.semantic_route_uid);
    }

    #[test]
    fn complementary_factor_at_same_jacobian_is_rejected_by_carrier() {
        let start = state();
        let pull = edge(
            "pull-first-factor",
            "E0",
            "J",
            "F0",
            DomainPredicate::AnyValidClass,
            "image:first-factor",
            Some(2),
        );
        let wrong_push = edge(
            "push-second-factor",
            "J",
            "E2",
            "F0",
            DomainPredicate::ExactCarrier {
                carrier_uid: "image:second-factor".to_owned(),
            },
            "carrier:E2",
            Some(2),
        );
        let request = ComposeRequest::new(
            start,
            vec![pull, wrong_push],
            ComposeMode::SupportedOnly,
            BTreeSet::new(),
            Vec::new(),
        );
        assert!(matches!(
            compose_path(&request),
            Err(ClosureError::ExecutionDomainRejected { .. })
                | Err(ClosureError::SubgroupDomainRejected { .. })
        ));
    }

    #[test]
    fn same_cardinality_but_distinct_field_uid_is_rejected() {
        let start = state();
        let mismatch = edge(
            "field-mismatch",
            "E0",
            "J",
            "other-field-same-size",
            DomainPredicate::AnyValidClass,
            "image:mismatch",
            Some(2),
        );
        let request = ComposeRequest::new(
            start,
            vec![mismatch],
            ComposeMode::SupportedOnly,
            BTreeSet::new(),
            Vec::new(),
        );
        assert!(matches!(
            compose_path(&request),
            Err(ClosureError::FieldMismatch { .. })
        ));
    }

    #[test]
    fn non_coprime_recovery_multiplier_remains_unresolved() {
        let mut start = state();
        start.origin.annihilator_decimal = "6".to_owned();
        start.state_uid = derive_state_uid(&start).unwrap();
        let transfer = edge(
            "degree-two",
            "E0",
            "J",
            "F0",
            DomainPredicate::AnyValidClass,
            "image:two",
            Some(2),
        );
        let request = ComposeRequest::new(
            start,
            vec![transfer],
            ComposeMode::SupportedOnly,
            BTreeSet::new(),
            Vec::new(),
        );
        let certificate = compose_path(&request).unwrap();
        assert_eq!(
            certificate.recovery_multiplier_mod_annihilator.as_deref(),
            Some("2")
        );
        assert_eq!(certificate.recovery_inverse_mod_annihilator, None);
        assert_eq!(certificate.recovery_status, ClaimStatus::Unknown);
        assert!(certificate
            .open_obligations
            .contains(&"core.recovery".to_owned()));
    }

    #[test]
    fn hyperelliptic_transfer_scalar_effect_cannot_contradict_supported_claims() {
        let mut zero = edge(
            "zero-factor",
            "E0",
            "J",
            "F0",
            DomainPredicate::AnyValidClass,
            "image:zero-factor",
            Some(1),
        );
        zero.subgroup_transport.effect = TransportEffect::MultiplyScalar {
            factor_decimal: "0".to_owned(),
            destination_carrier_uid: "image:zero-factor".to_owned(),
        };
        zero.edge_uid = zero.derived_uid().unwrap();
        let zero_request = ComposeRequest::new(
            state(),
            vec![zero],
            ComposeMode::SupportedOnly,
            BTreeSet::new(),
            Vec::new(),
        );
        assert!(matches!(
            compose_path(&zero_request),
            Err(ClosureError::InvalidDecimal { .. })
        ));

        let mut start = state();
        start.origin.annihilator_decimal = "6".to_owned();
        start.state_uid = derive_state_uid(&start).unwrap();
        let mut non_coprime = edge(
            "non-coprime-factor",
            "E0",
            "J",
            "F0",
            DomainPredicate::AnyValidClass,
            "image:non-coprime",
            Some(1),
        );
        non_coprime.subgroup_transport.effect = TransportEffect::MultiplyScalar {
            factor_decimal: "2".to_owned(),
            destination_carrier_uid: "image:non-coprime".to_owned(),
        };
        non_coprime.edge_uid = non_coprime.derived_uid().unwrap();
        let non_coprime_request = ComposeRequest::new(
            start,
            vec![non_coprime],
            ComposeMode::SupportedOnly,
            BTreeSet::new(),
            Vec::new(),
        );
        assert!(matches!(
            compose_path(&non_coprime_request),
            Err(ClosureError::RefutedTransport { ref obligation, .. })
                if obligation == "exact_order_scalar_coprimality"
        ));

        let mut non_coprime_start = state();
        non_coprime_start.origin.annihilator_decimal = "6".to_owned();
        non_coprime_start.scalar_mod_annihilator = "2".to_owned();
        non_coprime_start.state_uid = derive_state_uid(&non_coprime_start).unwrap();
        let preserve = edge(
            "non-coprime-start",
            "E0",
            "J",
            "F0",
            DomainPredicate::AnyValidClass,
            "image:non-coprime-start",
            Some(1),
        );
        let non_coprime_start_request = ComposeRequest::new(
            non_coprime_start,
            vec![preserve],
            ComposeMode::SupportedOnly,
            BTreeSet::new(),
            Vec::new(),
        );
        assert!(matches!(
            compose_path(&non_coprime_start_request),
            Err(ClosureError::RefutedTransport { ref obligation, .. })
                if obligation == "exact_order_scalar_coprimality"
        ));
    }

    #[test]
    fn supported_only_rejects_refuted_exact_order_transport() {
        let start = state();
        let mut transfer = edge(
            "refuted-order",
            "E0",
            "J",
            "F0",
            DomainPredicate::AnyValidClass,
            "image:refuted-order",
            Some(2),
        );
        transfer.subgroup_transport.exact_order = Claim::refuted("fixture", "known order collapse");
        transfer.edge_uid = transfer.derived_uid().unwrap();
        let request = ComposeRequest::new(
            start,
            vec![transfer],
            ComposeMode::SupportedOnly,
            BTreeSet::new(),
            Vec::new(),
        );
        assert!(matches!(
            compose_request(&request),
            Err(ClosureError::RefutedTransport { obligation, .. })
                if obligation == "exact_order"
        ));
    }

    #[test]
    fn verified_degree_one_wrappers_change_execution_not_semantic_identity() {
        let start = state();
        let substantive = edge(
            "substantive",
            "E0",
            "J",
            "F0",
            DomainPredicate::AnyValidClass,
            "image:substantive",
            Some(2),
        );
        let mut wrapper = edge(
            "wrapper",
            "J",
            "J-alt",
            "F0",
            DomainPredicate::ExactCarrier {
                carrier_uid: "image:substantive".to_owned(),
            },
            "image:substantive",
            Some(1),
        );
        wrapper.kind = EdgeKind::SameFieldIsomorphism;
        wrapper.construction_uid = "coordinate-wrapper".to_owned();
        wrapper.map_degree_decimal = "1".to_owned();
        for obligation in [
            "existence",
            "explicit_construction",
            "map_correctness",
            "subgroup_preservation",
        ] {
            wrapper
                .obligations
                .insert(obligation.to_owned(), supported());
        }
        wrapper.edge_uid = wrapper.derived_uid().unwrap();

        let context =
            SemanticIdentityContext::from_verified_wrappers(std::slice::from_ref(&wrapper))
                .unwrap();
        let direct =
            semantic_route_uid(&start, std::slice::from_ref(&substantive), &context).unwrap();
        let wrapped =
            semantic_route_uid(&start, &[substantive.clone(), wrapper.clone()], &context).unwrap();
        assert_eq!(direct, wrapped);
        assert_ne!(
            execution_path_uid(&start, std::slice::from_ref(&substantive.edge_uid)).unwrap(),
            execution_path_uid(&start, &[substantive.edge_uid, wrapper.edge_uid]).unwrap()
        );
    }

    #[test]
    fn status_lattice_is_fail_closed() {
        assert_eq!(
            ClaimStatus::aggregate([
                ClaimStatus::Supported,
                ClaimStatus::NotApplicable,
                ClaimStatus::Unknown,
            ]),
            ClaimStatus::Unknown
        );
        assert_eq!(
            ClaimStatus::aggregate([ClaimStatus::Supported, ClaimStatus::Refuted]),
            ClaimStatus::Refuted
        );
        assert_eq!(
            ClaimStatus::aggregate([ClaimStatus::NotApplicable]),
            ClaimStatus::NotApplicable
        );
    }

    #[test]
    fn canonical_identity_rejects_floats_and_sorts_object_keys() {
        let left = serde_json::json!({"b": 2, "a": 1});
        let right = serde_json::json!({"a": 1, "b": 2});
        assert_eq!(
            stable_uid("urn:test:", &left).unwrap(),
            stable_uid("urn:test:", &right).unwrap()
        );
        assert!(matches!(
            stable_uid("urn:test:", &serde_json::json!({"x": 1.25})),
            Err(ClosureError::CanonicalJson { .. })
        ));
    }
}

//! Strict CLI-facing records for typed transfer composition.
//!
//! The arithmetic and certificate kernel lives in
//! `cryptanalysis::transfer_closure`.  This module adds only the stable command
//! envelope: a normalized replay request, a content-bound result identifier,
//! exact replay verification, and a narrow representation for a certificate-
//! backed refutation.  In particular, a refuted ordered path says nothing
//! about other paths or the existence of another cover.

use crypto_lib::cryptanalysis::transfer_closure::{
    compose_request as compose_core_request, stable_uid, ClaimStatus, ClosureError, ComposeRequest,
    PathCertificate, TransportEffect,
};
use serde::{Deserialize, Serialize};
use std::fmt;

pub const COMPOSITION_SCHEMA: &str = "curve-transfer-composition/v1";
pub const COMPOSITION_VERIFICATION_SCHEMA: &str = "curve-transfer-composition-verification/v1";
pub const COMPOSITION_CLAIM_BOUNDARY: &str = "This record structurally replays one ordered path on one carried subgroup using caller-supplied typed claims and identifiers. This layer does not authenticate arithmetic, object or field definitions, or evidence references. A supported path, candidate, or refutation is not evidence of universal coverage, nonexistence of another cover or path, solver existence, or computational advantage.";
pub const REFUTATION_SCOPE: &str = "exact_ordered_path_and_carried_subgroup_only";

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CompositionStatus {
    Supported,
    CandidateWithOpenObligations,
    Refuted,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum CompositionRefutationKind {
    ZeroTransport {
        edge_uid: String,
    },
    RefutedTransport {
        edge_uid: String,
        obligation: String,
    },
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CompositionRefutation {
    pub scope: String,
    pub reason: String,
    pub detail: CompositionRefutationKind,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CompositionRecord {
    pub schema_version: String,
    pub composition_uid: String,
    pub status: CompositionStatus,
    pub request_uid: String,
    pub request: ComposeRequest,
    pub certificate: Option<PathCertificate>,
    pub refutation: Option<CompositionRefutation>,
    pub claim_boundary: String,
}

#[derive(Serialize)]
struct CompositionIdentityPreimage<'a> {
    schema_version: &'static str,
    status: CompositionStatus,
    request_uid: &'a str,
    request: &'a ComposeRequest,
    certificate: &'a Option<PathCertificate>,
    refutation: &'a Option<CompositionRefutation>,
    claim_boundary: &'static str,
}

impl CompositionRecord {
    fn expected_uid(&self) -> Result<String, CompositionCliError> {
        stable_uid(
            "urn:curve-transfer-composition:1:sha256:",
            &CompositionIdentityPreimage {
                schema_version: COMPOSITION_SCHEMA,
                status: self.status,
                request_uid: &self.request_uid,
                request: &self.request,
                certificate: &self.certificate,
                refutation: &self.refutation,
                claim_boundary: COMPOSITION_CLAIM_BOUNDARY,
            },
        )
        .map_err(CompositionCliError::Core)
    }

    fn seal(mut self) -> Result<Self, CompositionCliError> {
        self.composition_uid = self.expected_uid()?;
        Ok(self)
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CompositionVerification {
    pub schema_version: String,
    pub status: String,
    pub composition_uid: String,
    pub request_uid: String,
    pub composition_status: CompositionStatus,
    pub claim_boundary: String,
}

#[derive(Debug)]
pub enum CompositionCliError {
    Json(String),
    Core(ClosureError),
    UnsupportedRecordSchema { supplied: String },
    RecordMismatch,
}

impl fmt::Display for CompositionCliError {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Json(reason) => write!(out, "composition JSON: {reason}"),
            Self::Core(error) => write!(out, "composition request: {error}"),
            Self::UnsupportedRecordSchema { supplied } => write!(
                out,
                "unsupported composition record schema `{supplied}`; expected {COMPOSITION_SCHEMA}"
            ),
            Self::RecordMismatch => {
                write!(out, "composition record differs from deterministic replay")
            }
        }
    }
}

impl std::error::Error for CompositionCliError {}

/// Parse a strict request and compose it. Input-size enforcement remains in
/// the parent binary so stdin and file inputs share one limit.
pub fn compose_request_bytes(input: &[u8]) -> Result<CompositionRecord, CompositionCliError> {
    let value = serde_json::from_slice::<serde_json::Value>(input)
        .map_err(|error| CompositionCliError::Json(error.to_string()))?;
    if let Some(obligations) = value
        .get("required_obligations")
        .and_then(serde_json::Value::as_array)
    {
        let mut seen = std::collections::BTreeSet::new();
        for obligation in obligations.iter().filter_map(serde_json::Value::as_str) {
            if !seen.insert(obligation) {
                return Err(CompositionCliError::Json(
                    "required_obligations must contain unique strings".to_owned(),
                ));
            }
        }
    }
    let request = serde_json::from_value::<ComposeRequest>(value)
        .map_err(|error| CompositionCliError::Json(error.to_string()))?;
    compose(request)
}

/// Produce a deterministic command record. Only the two certificate-backed
/// negative outcomes are records with `status = refuted`; malformed joins,
/// fields, UIDs, domains, and schemas remain command errors.
pub fn compose(request: ComposeRequest) -> Result<CompositionRecord, CompositionCliError> {
    let request = request.normalized().map_err(CompositionCliError::Core)?;
    let request_uid = request.request_uid().map_err(CompositionCliError::Core)?;
    match compose_core_request(&request) {
        Ok(certificate) => {
            certificate.validate().map_err(CompositionCliError::Core)?;
            let status = supported_certificate(&certificate);
            CompositionRecord {
                schema_version: COMPOSITION_SCHEMA.to_owned(),
                composition_uid: String::new(),
                status,
                request_uid,
                request,
                certificate: Some(certificate),
                refutation: None,
                claim_boundary: COMPOSITION_CLAIM_BOUNDARY.to_owned(),
            }
            .seal()
        }
        Err(ClosureError::ZeroTransport { edge_uid }) => CompositionRecord {
            schema_version: COMPOSITION_SCHEMA.to_owned(),
            composition_uid: String::new(),
            status: CompositionStatus::Refuted,
            request_uid,
            request,
            certificate: None,
            refutation: Some(CompositionRefutation {
                scope: REFUTATION_SCOPE.to_owned(),
                reason: "the certified edge has zero effect on the carried subgroup".to_owned(),
                detail: CompositionRefutationKind::ZeroTransport { edge_uid },
            }),
            claim_boundary: COMPOSITION_CLAIM_BOUNDARY.to_owned(),
        }
        .seal(),
        Err(ClosureError::RefutedTransport {
            edge_uid,
            obligation,
        }) => CompositionRecord {
            schema_version: COMPOSITION_SCHEMA.to_owned(),
            composition_uid: String::new(),
            status: CompositionStatus::Refuted,
            request_uid,
            request,
            certificate: None,
            refutation: Some(CompositionRefutation {
                scope: REFUTATION_SCOPE.to_owned(),
                reason: format!("the certified edge refutes transport obligation {obligation}"),
                detail: CompositionRefutationKind::RefutedTransport {
                    edge_uid,
                    obligation,
                },
            }),
            claim_boundary: COMPOSITION_CLAIM_BOUNDARY.to_owned(),
        }
        .seal(),
        Err(error) => Err(CompositionCliError::Core(error)),
    }
}

/// Parse a strict record and independently replay its embedded request.
pub fn verify_composition_bytes(
    input: &[u8],
) -> Result<CompositionVerification, CompositionCliError> {
    let record = serde_json::from_slice::<CompositionRecord>(input)
        .map_err(|error| CompositionCliError::Json(error.to_string()))?;
    verify_composition(&record)
}

pub fn verify_composition(
    record: &CompositionRecord,
) -> Result<CompositionVerification, CompositionCliError> {
    if record.schema_version != COMPOSITION_SCHEMA {
        return Err(CompositionCliError::UnsupportedRecordSchema {
            supplied: record.schema_version.clone(),
        });
    }
    // Verification consumes an already-formed result envelope.  Any failure
    // to replay its embedded request is therefore a record mismatch, not a
    // fresh compose-command diagnostic: otherwise a tampered obligation could
    // escape the deterministic-record error contract via a core error.
    let replay =
        compose(record.request.clone()).map_err(|_| CompositionCliError::RecordMismatch)?;
    if replay != *record {
        return Err(CompositionCliError::RecordMismatch);
    }
    Ok(CompositionVerification {
        schema_version: COMPOSITION_VERIFICATION_SCHEMA.to_owned(),
        status: "verified".to_owned(),
        composition_uid: record.composition_uid.clone(),
        request_uid: record.request_uid.clone(),
        composition_status: record.status,
        claim_boundary: COMPOSITION_CLAIM_BOUNDARY.to_owned(),
    })
}

fn supported_certificate(certificate: &PathCertificate) -> CompositionStatus {
    let supported_origin =
        certificate.request.start_state.origin.exact_order.status == ClaimStatus::Supported;
    let supported_edges = certificate.request.edges.iter().all(|edge| {
        edge.subgroup_transport.image_nonzero.status == ClaimStatus::Supported
            && edge.subgroup_transport.image_annihilation.status == ClaimStatus::Supported
            && edge.subgroup_transport.exact_order.status == ClaimStatus::Supported
            && !matches!(edge.subgroup_transport.effect, TransportEffect::Unknown)
    });
    let supported_obligations = certificate
        .obligations
        .values()
        .all(|status| matches!(status, ClaimStatus::Supported | ClaimStatus::NotApplicable));
    if supported_origin && supported_edges && supported_obligations {
        CompositionStatus::Supported
    } else {
        CompositionStatus::CandidateWithOpenObligations
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crypto_lib::cryptanalysis::transfer_closure::{
        derive_state_uid, Claim, ComposeMode, DomainPredicate, EdgeKind, RecoveryLaw,
        SubgroupOrigin, SubgroupState, SubgroupTransport, TypedEdge, Witness,
    };
    use serde_json::json;
    use std::collections::{BTreeMap, BTreeSet};
    use std::{fs, path::PathBuf};

    fn supported() -> Claim {
        Claim::supported("exact fixture", "replayed fixture evidence")
    }

    fn start_state() -> SubgroupState {
        let mut state = SubgroupState {
            state_uid: String::new(),
            origin: SubgroupOrigin {
                ec1: "EC1-test".to_owned(),
                curve_uid: "urn:curve:test".to_owned(),
                annihilator_decimal: "29".to_owned(),
                generator_witness_sha256: "11".repeat(32),
                exact_order: supported(),
            },
            current_object_uid: "urn:object:elliptic:test".to_owned(),
            current_field_uid: "urn:field:test".to_owned(),
            carrier_uid: "urn:carrier:source".to_owned(),
            scalar_mod_annihilator: "1".to_owned(),
            witness: Witness::ExactCoordinates {
                sha256: "22".repeat(32),
            },
            lineage: Vec::new(),
        };
        state.state_uid = derive_state_uid(&state).expect("state UID");
        state
    }

    fn edge(effect: TransportEffect) -> TypedEdge {
        let mut obligations = BTreeMap::new();
        for name in [
            "existence",
            "explicit_construction",
            "map_correctness",
            "subgroup_preservation",
        ] {
            obligations.insert(name.to_owned(), supported());
        }
        let mut edge = TypedEdge {
            edge_uid: String::new(),
            construction_uid: "urn:construction:test".to_owned(),
            map_artifact_uid: "urn:map:test".to_owned(),
            kind: EdgeKind::CoverPullback,
            src_object_uid: "urn:object:elliptic:test".to_owned(),
            dst_object_uid: "urn:object:jacobian:test".to_owned(),
            src_field_uid: "urn:field:test".to_owned(),
            dst_field_uid: "urn:field:test".to_owned(),
            map_degree_decimal: "2".to_owned(),
            execution_domain: DomainPredicate::ExactCarrier {
                carrier_uid: "urn:carrier:source".to_owned(),
            },
            subgroup_transport: SubgroupTransport {
                input: DomainPredicate::ExactCarrier {
                    carrier_uid: "urn:carrier:source".to_owned(),
                },
                effect,
                image_nonzero: supported(),
                image_annihilation: supported(),
                exact_order: supported(),
                witness_sha256: Some("33".repeat(32)),
            },
            recovery: Some(RecoveryLaw {
                recovery_edge_uid: "urn:edge:recovery:test".to_owned(),
                multiplier_decimal: "2".to_owned(),
                scope: DomainPredicate::ExactCarrier {
                    carrier_uid: "urn:carrier:source".to_owned(),
                },
                identity: supported(),
            }),
            obligations,
            costs: Vec::new(),
        };
        edge.edge_uid = edge.derived_uid().expect("edge UID");
        edge
    }

    fn request(effect: TransportEffect) -> ComposeRequest {
        ComposeRequest::new(
            start_state(),
            vec![edge(effect)],
            ComposeMode::SupportedOnly,
            BTreeSet::new(),
            Vec::new(),
        )
    }

    #[test]
    fn supported_record_round_trips_by_exact_replay() {
        let record = compose(request(TransportEffect::PreserveScalar {
            destination_carrier_uid: "urn:carrier:image".to_owned(),
        }))
        .expect("compose supported path");
        assert_eq!(record.status, CompositionStatus::Supported);
        let certificate = record.certificate.as_ref().expect("certificate");
        assert!(certificate
            .certificate_uid
            .starts_with("urn:curve-transfer-path-certificate:1:sha256:"));
        assert_eq!(
            certificate.recovery_multiplier_mod_annihilator.as_deref(),
            Some("2")
        );
        assert_eq!(
            certificate.recovery_inverse_mod_annihilator.as_deref(),
            Some("15")
        );
        assert!(record.refutation.is_none());

        let encoded = serde_json::to_vec(&record).expect("encode record");
        let verified = verify_composition_bytes(&encoded).expect("verify replay");
        assert_eq!(verified.status, "verified");
        assert_eq!(verified.composition_uid, record.composition_uid);
    }

    #[test]
    fn zero_effect_is_exact_scope_refutation_and_replays() {
        let record = compose(request(TransportEffect::Zero)).expect("compose refutation");
        assert_eq!(record.status, CompositionStatus::Refuted);
        assert!(record.certificate.is_none());
        let refutation = record.refutation.as_ref().expect("refutation");
        assert_eq!(refutation.scope, REFUTATION_SCOPE);
        assert!(matches!(
            &refutation.detail,
            CompositionRefutationKind::ZeroTransport { .. }
        ));
        verify_composition(&record).expect("verify refutation replay");
    }

    #[test]
    fn refuted_claim_is_not_misclassified_as_invalid_input() {
        let mut request = request(TransportEffect::PreserveScalar {
            destination_carrier_uid: "urn:carrier:image".to_owned(),
        });
        request.edges[0].subgroup_transport.image_nonzero =
            Claim::refuted("exact fixture", "zero image was replayed");
        request.edges[0].edge_uid = request.edges[0].derived_uid().expect("edge UID");
        let record = compose(request).expect("compose refuted claim");
        let refutation = record.refutation.expect("refutation");
        assert!(matches!(
            refutation.detail,
            CompositionRefutationKind::RefutedTransport { ref obligation, .. }
                if obligation == "image_nonzero"
        ));
    }

    #[test]
    fn field_mismatch_remains_invalid_request() {
        let mut request = request(TransportEffect::PreserveScalar {
            destination_carrier_uid: "urn:carrier:image".to_owned(),
        });
        request.edges[0].src_field_uid = "urn:field:different".to_owned();
        request.edges[0].edge_uid = request.edges[0].derived_uid().expect("edge UID");
        assert!(matches!(
            compose(request),
            Err(CompositionCliError::Core(
                ClosureError::FieldMismatch { .. }
            ))
        ));
    }

    #[test]
    fn tampered_result_and_required_obligation_fail_replay() {
        let record = compose(request(TransportEffect::PreserveScalar {
            destination_carrier_uid: "urn:carrier:image".to_owned(),
        }))
        .expect("compose supported path");

        let mut tampered_uid = record.clone();
        tampered_uid.composition_uid = "urn:curve-transfer-composition:1:sha256:00".to_owned();
        assert!(matches!(
            verify_composition(&tampered_uid),
            Err(CompositionCliError::RecordMismatch)
        ));

        let mut tampered_request = record;
        tampered_request
            .request
            .required_obligations
            .insert("silently_added_obligation".to_owned());
        assert!(matches!(
            verify_composition(&tampered_request),
            Err(CompositionCliError::RecordMismatch)
        ));
    }

    #[test]
    fn strict_request_parser_rejects_unknown_fields() {
        let request = request(TransportEffect::PreserveScalar {
            destination_carrier_uid: "urn:carrier:image".to_owned(),
        });
        let mut value = serde_json::to_value(request).expect("request value");
        value["unexpected"] = json!(true);
        let bytes = serde_json::to_vec(&value).expect("request bytes");
        assert!(matches!(
            compose_request_bytes(&bytes),
            Err(CompositionCliError::Json(_))
        ));
    }

    #[test]
    fn strict_request_parser_rejects_duplicate_sets_and_invalid_evidence() {
        let request = request(TransportEffect::PreserveScalar {
            destination_carrier_uid: "urn:carrier:image".to_owned(),
        });
        let mut value = serde_json::to_value(&request).expect("request value");
        value["required_obligations"] = json!(["map_correctness", "map_correctness"]);
        let bytes = serde_json::to_vec(&value).expect("request bytes");
        assert!(matches!(
            compose_request_bytes(&bytes),
            Err(CompositionCliError::Json(_))
        ));

        let mut invalid_evidence = request;
        invalid_evidence.edges[0]
            .obligations
            .get_mut("existence")
            .expect("existence obligation")
            .evidence_refs = vec!["fixture:one".to_owned(), "fixture:one".to_owned()];
        assert!(matches!(
            compose(invalid_evidence),
            Err(CompositionCliError::Core(
                ClosureError::DuplicateEvidenceReference { .. }
            ))
        ));
    }

    #[test]
    fn committed_synthetic_composition_fixture_replays() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let fixture_root = root.join("research/curve_transfer_infrastructure_20261118");
        let request_path = fixture_root.join("typed-compose-request.json");
        let result_path = fixture_root.join("typed-compose-result.json");
        let verification_path = fixture_root.join("typed-compose-verification.json");

        let record = compose(request(TransportEffect::PreserveScalar {
            destination_carrier_uid: "urn:carrier:image".to_owned(),
        }))
        .expect("compose fixture");
        let verification = verify_composition(&record).expect("verify fixture");
        if std::env::var_os("CURVE_TRANSFER_REFRESH_TYPED_FIXTURES").is_some() {
            for (path, value) in [
                (
                    &request_path,
                    serde_json::to_value(&record.request).expect("request value"),
                ),
                (
                    &result_path,
                    serde_json::to_value(&record).expect("result value"),
                ),
                (
                    &verification_path,
                    serde_json::to_value(&verification).expect("verification value"),
                ),
            ] {
                let encoded = serde_json::to_string_pretty(&value).expect("encode fixture") + "\n";
                fs::write(path, encoded).expect("write fixture");
            }
        }

        let saved_request = fs::read(&request_path).expect("read request fixture");
        let saved_result = fs::read(&result_path).expect("read result fixture");
        let saved_verification = fs::read(&verification_path).expect("read verification fixture");
        assert_eq!(
            compose_request_bytes(&saved_request).expect("replay request"),
            record
        );
        assert_eq!(
            verify_composition_bytes(&saved_result).expect("replay result"),
            verification
        );
        assert_eq!(
            serde_json::from_slice::<CompositionVerification>(&saved_verification)
                .expect("decode verification"),
            verification
        );
    }
}

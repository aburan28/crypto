//! Exact consumption of the merged small-field structural-fixture amendment.

use crate::formula::sha256_hex;
use prime31_selector_sat::ir::RELATION_SCHEMA;
use prime31_selector_sat::{
    AffinePoint, Curve, RelationSpec, SelectorWitness, SlotDomain, W8_ODD_WEIGHTS,
};
use serde::{Deserialize, Serialize};

const AMENDMENT_JSON: &str = include_str!("../../structural-fixture-amendment.json");
const VERIFIER_RS: &str = include_str!("../../verify_structural_fixtures.rs");
const PROTOCOL_JSON: &str = include_str!("../../protocol.json");

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
pub struct StructuralFixture {
    pub field_bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub split: String,
    pub case_id: String,
    pub base_points: Vec<[u64; 2]>,
    pub target: [u64; 2],
    pub relation_bytes: usize,
    pub relation_sha256: String,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
pub struct StructuralFixtureAudit {
    pub schema: String,
    pub fixtures_checked: usize,
    pub verifier_sha256: String,
    pub candidate_solver_invocations: u64,
}

#[derive(Debug, Deserialize)]
struct Amendment {
    schema: String,
    construction: Construction,
    fixtures: Vec<StructuralFixture>,
    verification: Verification,
    candidate_solver_invocations: u64,
    source_execution_authorized: bool,
}

#[derive(Debug, Deserialize)]
struct Construction {
    base_size: usize,
    weights: Vec<u64>,
    target_indices: [usize; 8],
    target_signs_negated: [bool; 8],
}

#[derive(Debug, Deserialize)]
struct Verification {
    path: String,
    sha256: String,
}

#[derive(Debug, Deserialize)]
struct Protocol {
    amendments: Vec<ProtocolAmendment>,
    structural: ProtocolStructural,
}

#[derive(Debug, Deserialize)]
struct ProtocolAmendment {
    id: String,
    machine_path: String,
}

#[derive(Debug, Deserialize)]
struct ProtocolStructural {
    development_field_bits: Vec<u32>,
    holdout_field_bits: Vec<u32>,
    small_field_relation_fixture: String,
}

pub fn structural_fixture_relation(field_bits: u32) -> Result<RelationSpec, String> {
    let amendment = load_amendment()?;
    let fixture = amendment
        .fixtures
        .iter()
        .find(|fixture| fixture.field_bits == field_bits)
        .ok_or_else(|| format!("no frozen structural fixture at width {field_bits}"))?;
    relation_from_fixture(fixture, &amendment.construction)
}

pub fn structural_fixture_control_witness() -> Result<SelectorWitness, String> {
    let amendment = load_amendment()?;
    Ok(SelectorWitness {
        indices: amendment.construction.target_indices,
        signs: amendment.construction.target_signs_negated,
    })
}

pub fn verify_structural_fixture_amendment() -> Result<StructuralFixtureAudit, String> {
    let amendment = load_amendment()?;
    for fixture in &amendment.fixtures {
        relation_from_fixture(fixture, &amendment.construction)?;
    }
    Ok(StructuralFixtureAudit {
        schema: amendment.schema,
        fixtures_checked: amendment.fixtures.len(),
        verifier_sha256: amendment.verification.sha256,
        candidate_solver_invocations: 0,
    })
}

fn load_amendment() -> Result<Amendment, String> {
    let amendment: Amendment = serde_json::from_str(AMENDMENT_JSON)
        .map_err(|error| format!("parse structural-fixture-amendment.json: {error}"))?;
    let protocol: Protocol = serde_json::from_str(PROTOCOL_JSON)
        .map_err(|error| format!("parse protocol.json structural fixture: {error}"))?;
    if amendment.schema != "prime31.rcb-selector-structural-fixture-amendment/v1" {
        return Err(format!(
            "unexpected structural-fixture schema {:?}",
            amendment.schema
        ));
    }
    if amendment.candidate_solver_invocations != 0 || amendment.source_execution_authorized {
        return Err("structural-fixture amendment crosses its execution boundary".into());
    }
    if amendment.construction.base_size != 4 || amendment.construction.weights != W8_ODD_WEIGHTS {
        return Err("structural-fixture construction differs from frozen B4 weights".into());
    }
    if amendment.verification.path != "verify_structural_fixtures.rs"
        || sha256_hex(VERIFIER_RS.as_bytes()) != amendment.verification.sha256
    {
        return Err("structural-fixture verifier pin mismatch".into());
    }
    let pins = protocol
        .amendments
        .iter()
        .filter(|pin| pin.id == "structural-relations-b4-planted-v1")
        .collect::<Vec<_>>();
    if pins.len() != 1
        || pins[0].machine_path != "structural-fixture-amendment.json"
        || protocol.structural.small_field_relation_fixture != "structural-fixture-amendment.json"
    {
        return Err("protocol does not bind the structural-fixture amendment".into());
    }
    let development = amendment
        .fixtures
        .iter()
        .filter(|fixture| fixture.split == "development")
        .map(|fixture| fixture.field_bits)
        .collect::<Vec<_>>();
    let holdout = amendment
        .fixtures
        .iter()
        .filter(|fixture| fixture.split == "structural_holdout")
        .map(|fixture| fixture.field_bits)
        .collect::<Vec<_>>();
    if development != vec![5, 7, 13]
        || holdout != protocol.structural.holdout_field_bits
        || protocol.structural.development_field_bits != vec![5, 7, 13, 31]
    {
        return Err("structural-fixture split roster mismatch".into());
    }
    Ok(amendment)
}

fn relation_from_fixture(
    fixture: &StructuralFixture,
    construction: &Construction,
) -> Result<RelationSpec, String> {
    let curve = Curve {
        p: fixture.p,
        a: fixture.a,
        b: fixture.b,
        order: Some(fixture.order),
    };
    curve.validate()?;
    if fixture.p.checked_add(1) != Some(1u64 << fixture.field_bits) {
        return Err(format!("F_{} field-width mismatch", fixture.p));
    }
    let canonical = curve.canonical_base(construction.base_size)?;
    let frozen_base = fixture
        .base_points
        .iter()
        .map(|point| AffinePoint {
            x: point[0],
            y: point[1],
        })
        .collect::<Vec<_>>();
    if canonical != frozen_base {
        return Err(format!("F_{} canonical base mismatch", fixture.p));
    }
    let slots = W8_ODD_WEIGHTS
        .iter()
        .enumerate()
        .map(|(slot, weight)| {
            let points = canonical
                .iter()
                .map(|point| {
                    curve.scalar_mul(*weight, *point).ok_or_else(|| {
                        format!("F_{} weighted slot {slot} reached identity", fixture.p)
                    })
                })
                .collect::<Result<Vec<_>, _>>()?;
            Ok(SlotDomain {
                label: format!("w{weight}"),
                points,
            })
        })
        .collect::<Result<Vec<_>, String>>()?;
    let target = AffinePoint {
        x: fixture.target[0],
        y: fixture.target[1],
    };
    let relation = RelationSpec {
        schema: RELATION_SCHEMA.into(),
        case_id: fixture.case_id.clone(),
        curve,
        target,
        slots,
    };
    relation.validate().map_err(|error| error.to_string())?;
    let replayed = relation
        .replay(
            &construction.target_indices,
            &construction.target_signs_negated,
        )
        .ok_or_else(|| format!("F_{} frozen planted word sums to identity", fixture.p))?;
    if replayed != target {
        return Err(format!("F_{} frozen target replay mismatch", fixture.p));
    }
    let bytes = serde_json::to_vec(&relation).map_err(|error| error.to_string())?;
    let digest = sha256_hex(&bytes);
    if bytes.len() != fixture.relation_bytes || digest != fixture.relation_sha256 {
        return Err(format!(
            "F_{} canonical relation digest mismatch",
            fixture.p
        ));
    }
    Ok(relation)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_merged_structural_fixtures_replay_exactly() {
        let audit = verify_structural_fixture_amendment().unwrap();
        assert_eq!(audit.fixtures_checked, 5);
        assert_eq!(audit.candidate_solver_invocations, 0);
        for bits in [5, 7, 13, 17, 19] {
            let relation = structural_fixture_relation(bits).unwrap();
            assert_eq!(relation.base_size(), 4);
            assert_eq!((relation.curve.p + 1).trailing_zeros(), bits);
        }
    }

    #[test]
    fn unpinned_width_is_rejected() {
        assert!(structural_fixture_relation(11).is_err());
    }
}

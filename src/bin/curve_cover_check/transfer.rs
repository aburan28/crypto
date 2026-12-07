//! Subgroup-transfer findings for the prime-field `prime_quadratic_pullback_v1`
//! family.
//!
//! For a registered prime-field row whose EC1 representation declares a
//! generator `G` and an exact odd subgroup order `r`, this module runs the
//! checked [`PrimeQuadraticCoverP`] backend on the certified cover
//! `C : v^2 = (u^2+c)^3 + A(u^2+c) + B`, `pi(u,v) = (u^2+c, v)` and records
//! the executable witnesses. A row may carry several representations: the
//! first one fully consistent with the row's model (generator on the curve,
//! `[r]G = O`) certifies; when no odd-order candidate is consistent, the row
//! stays `not_tested` and the evidence records the declared-data
//! inconsistency instead of failing the catalog:
//!
//! - `[r]G = O` on the target (the declared generator's order divides `r`);
//! - the functorial identities `pi_* pi^* = [2]` at `G` and
//!   `pi^* pi_* = 1 + deck_*` at `pi^*(G)`;
//! - `pi^*(G)` is non-trivial in `Jac(C)(F_p)`;
//! - [`PrimeSubgroupTransferStatus`] for the declared order.
//!
//! The order argument: `pi^*` is a homomorphism, so `ord(pi^*(G)) | ord(G)`;
//! conversely `pi_*(pi^*(G)) = [2]G` and the pushforward of an order-`m`
//! class has order dividing `m`, so `ord(G)/gcd(ord(G),2) | ord(pi^*(G))`.
//! `ord(G) | r` with `r` odd makes `ord(G)` odd, hence
//! `ord(pi^*(G)) = ord(G)` exactly: the pullback is injective on the declared
//! subgroup and a discrete log `d mod ord(G)` in `E(F_p)` is preserved by
//! `pi^*`. Solving the transported DLP in `Jac(C)(F_p)` remains the open cost
//! question; this record certifies only the transfer map.
//!
//! Field admission: the backend's strict domain requires the modulus inside
//! the deterministic primality-proof range. Rows outside it are certified
//! conditionally under [`FieldAdmission::ProbableStrongMR`]: the modulus
//! passed the module's 16-base strong Miller--Rabin screen with no
//! compositeness witness, and primality remains an input assumption — the
//! same convention the catalog's `field_check` already records for the cover
//! geometry itself. Every conditional conclusion says so in the evidence.

use super::checker::{Certificate, Field, Model};
use crypto_lib::prime_hyperelliptic::{
    prime_proof_evidence, prime_proof_status, FieldAdmission, PrimeEllipticPointP,
    PrimeProofStatus, PrimeQuadraticCoverP, PrimeSubgroupTransferStatus,
};
use num_bigint::BigUint;
use num_traits::Zero;
use serde_json::{json, Value};

/// The flat `subgroup_transfer` value and the structured evidence for one row.
pub(super) struct TransferFinding {
    pub flat: &'static str,
    pub evidence: Value,
}

fn parse_hex0x(value: &str) -> Result<BigUint, String> {
    let hex = value
        .strip_prefix("0x")
        .ok_or_else(|| format!("generator coordinate {value} is not 0x-hex"))?;
    BigUint::parse_bytes(hex.as_bytes(), 16).ok_or_else(|| format!("bad hex {value}"))
}

/// Every declared `(Gx, Gy, r)` from the row's EC1 representations that
/// carry a two-coordinate generator and a nonzero subgroup order, in
/// registry order. A row may carry more than one representation; the caller
/// certifies with the first whose generator lies on the row's model curve.
fn subgroup_candidates(row: &Value) -> Vec<(BigUint, BigUint, BigUint)> {
    let mut out = Vec::new();
    let Some(reps) = row["representations"].as_array() else {
        return out;
    };
    for rep in reps {
        let curve = &rep["curve"];
        let Some(generator) = curve["generator"].as_array() else {
            continue;
        };
        if generator.len() != 2 {
            continue;
        }
        let (Some(gx), Some(gy)) = (generator[0].as_str(), generator[1].as_str()) else {
            continue;
        };
        let order_text = match curve["subgroup_order"].as_str() {
            Some(text) => text.to_string(),
            None => match curve["subgroup_order"].as_u64() {
                Some(value) => value.to_string(),
                None => continue,
            },
        };
        let (Ok(gx), Ok(gy)) = (parse_hex0x(gx), parse_hex0x(gy)) else {
            continue;
        };
        let Some(order) = BigUint::parse_bytes(order_text.as_bytes(), 10) else {
            continue;
        };
        if !order.is_zero() {
            out.push((gx, gy, order));
        }
    }
    out
}

/// Compute the subgroup-transfer finding for one registry row, or `None` when
/// the row is outside the certified family (non-prime field, no declared
/// generator, or even declared order). Errors are internal inconsistencies:
/// the catalog turns them into a hard failure with the slug in context.
pub(super) fn subgroup_transfer_finding(
    row: &Value,
    m: &Model,
    cert: &Certificate,
) -> Result<Option<TransferFinding>, String> {
    if cert.construction != "prime_quadratic_pullback_v1" {
        return Ok(None);
    }
    let p = match m.field {
        Field::Prime(ref p) => p.clone(),
        _ => return Ok(None),
    };
    if p <= BigUint::from(3u32) {
        return Ok(None);
    }
    if m.normalization.is_some() {
        // The model was normalized to short Weierstrass form, so the
        // declared generator's coordinates live in the pre-normalization
        // model (Montgomery, Edwards, ...). Coordinate transport is not
        // implemented here; the row stays not_tested rather than being
        // certified against mismatched coordinates.
        return Ok(None);
    }
    let candidates: Vec<(BigUint, BigUint, BigUint)> = subgroup_candidates(row)
        .into_iter()
        // The injectivity argument needs the declared order odd.
        .filter(|(_, _, order)| order.bit(0))
        .collect();
    if candidates.is_empty() {
        return Ok(None);
    }

    let (admission, admission_label) = match prime_proof_status(&p) {
        PrimeProofStatus::ProvedU64 | PrimeProofStatus::ProvedPsi13 => {
            (FieldAdmission::Strict, "strict")
        }
        PrimeProofStatus::UnsupportedWithoutPrimalityCertificate => {
            (FieldAdmission::ProbableStrongMR, "probable_strong_mr")
        }
        // The catalog's own screen accepted this modulus, so the module's
        // stronger screen finding a compositeness witness would be an
        // inconsistency; do not certify, and let the row stay not_tested.
        PrimeProofStatus::Composite => return Ok(None),
    };

    // The certified shift is the certificate's own x-polynomial constant term:
    // x(u) = c + u^2 in ascending encoding.
    let shift = parse_hex0x(cert.x.first().ok_or("certificate x polynomial is empty")?)?;

    let cover = PrimeQuadraticCoverP::try_new_with_admission(
        p.clone(),
        m.a.clone(),
        m.b.clone(),
        shift,
        admission,
    )
    .map_err(|e| format!("subgroup-transfer cover construction failed: {e}"))?;
    cover
        .validate()
        .map_err(|e| format!("subgroup-transfer cover revalidation failed: {e}"))?;

    // Select the first declared representation that is fully consistent with
    // this row's model: generator on the curve (canonical coordinates) and
    // [order]G = O. A row may carry an inconsistent representation beside a
    // consistent one; registry order decides. When no odd-order candidate is
    // consistent, the row stays not_tested and the evidence records the
    // declared-data inconsistency instead of failing the whole catalog.
    let mut selected: Option<(BigUint, BigUint, BigUint)> = None;
    for (gx, gy, order) in candidates {
        let g = PrimeEllipticPointP::Affine {
            x: gx.clone(),
            y: gy.clone(),
        };
        if cover.validate_target_point(&g).is_err() {
            continue;
        }
        match cover.checked_target_scalar_mul(&g, &order) {
            Ok(PrimeEllipticPointP::Infinity) => {
                selected = Some((gx, gy, order));
                break;
            }
            Ok(_) => continue,
            Err(e) => {
                return Err(format!(
                    "subgroup-transfer scalar multiplication failed: {e}"
                ));
            }
        }
    }
    let Some((gx, gy, order)) = selected else {
        return Ok(Some(TransferFinding {
            flat: "not_tested",
            evidence: json!({
                "status": "declared_subgroup_data_inconsistent",
                "family": cert.construction,
                "note": "no declared representation with an odd subgroup order has a generator on this row's model curve satisfying [order]G = O; the transfer map is unaffected, the declared (generator, order) data for this row is inconsistent",
            }),
        }));
    };
    let g = PrimeEllipticPointP::Affine {
        x: gx.clone(),
        y: gy.clone(),
    };

    // Witness 1: [r]G = O — verified during selection above.

    // Witness 2: pi_* pi^* = [2] at G (the certificate errors on mismatch).
    let pull_push = cover
        .pull_push_composition_certificate(&g)
        .map_err(|e| format!("pull-push composition certificate failed: {e}"))?;

    // Witness 3: the pullback of the declared generator is non-trivial.
    let pullback = cover
        .pullback_point_class(&g)
        .map_err(|e| format!("pullback computation failed: {e}"))?;
    if pullback.is_identity() {
        return Err(
            "pullback of the declared generator is trivial: subgroup transfer is refuted".into(),
        );
    }

    // Witness 4: pi^* pi_* = 1 + deck_* at pi^*(G).
    let push_pull = cover
        .push_pull_composition_certificate(&pullback)
        .map_err(|e| format!("push-pull composition certificate failed: {e}"))?;

    // Classification for the declared order.
    let status = cover
        .subgroup_transfer_status(&order)
        .map_err(|e| format!("subgroup-transfer classification failed: {e}"))?;
    let (status_kind, degree_inverse) = match &status {
        PrimeSubgroupTransferStatus::InjectiveIfExactSubgroupOrder {
            degree_inverse_mod_order,
            ..
        } => (
            "injective_if_exact_subgroup_order",
            degree_inverse_mod_order.clone(),
        ),
        PrimeSubgroupTransferStatus::KernelIntersectionUnresolved { common_factor, .. } => {
            // Unreachable for the odd orders this module certifies.
            return Err(format!(
                "classification unresolved for an odd declared order (common factor {common_factor})"
            ));
        }
    };

    let flat = match admission {
        FieldAdmission::Strict => "tested_injective_odd_order",
        FieldAdmission::ProbableStrongMR => "tested_injective_odd_order_probable_field",
    };

    let field_prime_evidence =
        serde_json::to_value(prime_proof_evidence(&p)).map_err(|e| e.to_string())?;
    let field_prime_premise = if admission == FieldAdmission::ProbableStrongMR {
        json!("the modulus being prime is an input assumption (no compositeness witness in the 16-base deterministic screen, outside the strict proof range); all group-theoretic conclusions are conditional on it")
    } else {
        Value::Null
    };

    let evidence = json!({
        "family": cert.construction,
        "field_admission": admission_label,
        "field_prime_evidence": field_prime_evidence,
        "field_prime_premise": field_prime_premise,
        "witnesses": {
            "scalar_mul_order": "[order]G == infinity verified on the target curve",
            "pull_push_identity": pull_push.identity_holds,
            "push_pull_identity": push_pull.identity_holds,
            "pullback_nontrivial": true,
        },
        "declared_subgroup": {
            "order": order.to_string(),
            "order_parity": "odd",
            "generator": [format!("0x{gx:x}"), format!("0x{gy:x}")],
            "exactness": "external premise: the declared (generator, order) pair is exact (registry/EC1 input)",
        },
        "subgroup_transfer_status": {
            "kind": status_kind,
            "order": order.to_string(),
            "degree_inverse_mod_order": degree_inverse.to_string(),
        },
        "conclusion": "pi^* is injective on the declared odd-order subgroup: ord(pi^*(G)) = ord(G); a discrete log d mod ord(G) in E(F_p) is preserved by the pullback map",
        "open_part": "solving the transported DLP in Jac(C)(F_p) remains the open cost question; this record certifies only the transfer map",
    });

    Ok(Some(TransferFinding { flat, evidence }))
}

//! Prepared, key-independent arithmetic arms for the K-163 degree-45,641
//! endpoint study.
//!
//! This module deliberately separates deterministic correctness/counting from
//! wall-clock measurement.  It does not construct the isogeny: `prepare` in
//! the companion binary imports the generator image from the independently
//! checked forward/dual producer.  A scalar-arithmetic comparison is not an
//! ECDLP or weak-curve result.

use std::collections::BTreeMap;

use num_bigint::{BigInt, BigUint};
use num_traits::{One, Zero};
use serde::{Deserialize, Serialize};

use crate::binary_ecc::curve::{point_add, point_neg, scalar_mul};
use crate::binary_ecc::operation_tally::OperationTally;
use crate::binary_ecc::{BinaryCurve, BinaryPoint, F2mElement, F2mPoly};
use crate::cryptanalysis::k163_isogeny_admission::{ForwardDualPreflight, GAP_DEGREE};
use crate::hash::sha256::sha256;

pub const FIXTURE_SCHEMA: &str = "k163-degree45641-endpoint-fixture-v1";
pub const PANEL_SCHEMA: &str = "k163-degree45641-scalar-panel-v1";
pub const ENDPOINT_A6_HEX: &str = "7b575404640ce600978ba371e5885cb908ded72c4";
pub const RETAINED_GENERATOR_X_HEX: &str = "457fab51168db11117dc1614ced7e56c07ba0d957";
pub const SUBGROUP_ORDER_HEX: &str = "4000000000000000000020108a2e0cc0d99f8a5ef";
pub const RETAINED_GENERATOR_Y_HEX: &str = "7af3d03e5a17674b26b18daf51dbdc3094301257b";
pub const RETAINED_CERTIFICATE_PATH: &str =
    "research/k163_degree45641_admission_20261130/standalone/evidence/forward-dual.json";
pub const RETAINED_CERTIFICATE_SHA256: &str =
    "d0b2049ae4aa7f2217cb0f5d0f27f187a6398cb040c7c5cbe4731823a2437523";

const RETAINED_CERTIFICATE_BYTES: &[u8] = include_bytes!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/research/k163_degree45641_admission_20261130/standalone/evidence/forward-dual.json"
));

#[derive(Clone, Debug, Deserialize)]
struct RetainedForwardDualCertificate {
    schema: String,
    curve: String,
    degree: u64,
    forward_endpoint_a6_hex: String,
    dual_endpoint_a6_hex: String,
    dual_returns_to_source_model: bool,
    source_generator_forward_image_is_base_field: bool,
    dual_forward_composition_x_matches_degree: bool,
    forward_dual_composition_x_matches_degree: bool,
    forward_generator_y_hex: String,
    forward_generator_is_on_endpoint: bool,
    forward_generator_rejects_wrong_source_endpoint: bool,
    dual_forward_composition_signed_matches_degree: bool,
    forward_dual_composition_signed_matches_degree: bool,
    subgroup_generator_order_preserved: bool,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EndpointFixture {
    pub schema: String,
    pub curve: String,
    pub map_degree: u64,
    pub source_equation: String,
    pub endpoint_equation: String,
    pub endpoint_a6_hex: String,
    pub endpoint_generator_x_hex: String,
    pub endpoint_generator_y_hex: String,
    pub subgroup_order_hex: String,
    pub source_certificate: String,
    pub source_certificate_sha256: String,
}

impl EndpointFixture {
    /// Build the cost-study fixture from the frozen public forward/dual
    /// certificate without reconstructing the degree-45,641 maps.
    ///
    /// The certificate bytes are first bound to their retained SHA-256.  The
    /// missing x-coordinate is then recovered natively: for the retained y,
    /// we form the binary-curve cubic in x and compute its base-field roots as
    /// `gcd(f, X^(2^163) + X)`.  Exactly one base-field root is required.
    pub fn from_retained_certificate() -> Result<Self, String> {
        Self::from_retained_certificate_bytes(
            RETAINED_CERTIFICATE_BYTES,
            RETAINED_CERTIFICATE_SHA256,
        )
    }

    fn from_retained_certificate_bytes(
        bytes: &[u8],
        expected_sha256: &str,
    ) -> Result<Self, String> {
        let observed_sha256 = hex::encode(sha256(bytes));
        if observed_sha256 != expected_sha256 {
            return Err(format!(
                "retained certificate digest mismatch: expected {expected_sha256}, observed {observed_sha256}"
            ));
        }
        let certificate: RetainedForwardDualCertificate = serde_json::from_slice(bytes)
            .map_err(|error| format!("invalid retained forward/dual certificate: {error}"))?;
        Self::from_retained_certificate_fields(&certificate)
    }

    fn from_retained_certificate_fields(
        certificate: &RetainedForwardDualCertificate,
    ) -> Result<Self, String> {
        if certificate.schema != "k163-degree45641-forward-dual-v1"
            || certificate.curve != "sect163k1"
            || certificate.degree != GAP_DEGREE
            || certificate.forward_endpoint_a6_hex.to_ascii_lowercase() != ENDPOINT_A6_HEX
            || certificate.dual_endpoint_a6_hex.to_ascii_lowercase() != "1"
            || certificate.forward_generator_y_hex.to_ascii_lowercase() != RETAINED_GENERATOR_Y_HEX
        {
            return Err("retained certificate identity or fixed parameters differ".into());
        }
        if !certificate.dual_returns_to_source_model
            || !certificate.source_generator_forward_image_is_base_field
            || !certificate.dual_forward_composition_x_matches_degree
            || !certificate.forward_dual_composition_x_matches_degree
            || !certificate.forward_generator_is_on_endpoint
            || !certificate.forward_generator_rejects_wrong_source_endpoint
            || !certificate.dual_forward_composition_signed_matches_degree
            || !certificate.forward_dual_composition_signed_matches_degree
            || !certificate.subgroup_generator_order_preserved
        {
            return Err(
                "retained forward/dual certificate did not satisfy the fixture gates".into(),
            );
        }

        let endpoint_generator_x = unique_base_field_x(
            &certificate.forward_endpoint_a6_hex,
            &certificate.forward_generator_y_hex,
        )?;
        let fixture = Self {
            schema: FIXTURE_SCHEMA.into(),
            curve: certificate.curve.clone(),
            map_degree: certificate.degree,
            source_equation: "y^2+xy=x^3+x^2+1 over GF(2^163)".into(),
            endpoint_equation: format!(
                "y^2+xy=x^3+x^2+0x{} over GF(2^163)",
                certificate.forward_endpoint_a6_hex
            ),
            endpoint_a6_hex: certificate.forward_endpoint_a6_hex.clone(),
            endpoint_generator_x_hex: endpoint_generator_x.to_biguint().to_str_radix(16),
            endpoint_generator_y_hex: certificate.forward_generator_y_hex.clone(),
            subgroup_order_hex: SUBGROUP_ORDER_HEX.into(),
            source_certificate: RETAINED_CERTIFICATE_PATH.into(),
            source_certificate_sha256: RETAINED_CERTIFICATE_SHA256.into(),
        };
        fixture.curves()?;
        Ok(fixture)
    }

    pub fn from_forward_dual(result: &ForwardDualPreflight) -> Result<Self, String> {
        if !result.source_generator_forward_image_is_base_field
            || !result.forward_generator_is_on_endpoint
            || !result.subgroup_generator_order_preserved
            || !result.dual_returns_to_source_model
            || !result.dual_forward_composition_signed_matches_degree
            || !result.forward_dual_composition_signed_matches_degree
        {
            return Err("forward/dual producer did not satisfy the fixture gates".into());
        }
        Ok(Self {
            schema: FIXTURE_SCHEMA.into(),
            curve: "sect163k1".into(),
            map_degree: GAP_DEGREE,
            source_equation: "y^2+xy=x^3+x^2+1 over GF(2^163)".into(),
            endpoint_equation: format!(
                "y^2+xy=x^3+x^2+0x{} over GF(2^163)",
                result.forward_endpoint_a6_hex
            ),
            endpoint_a6_hex: result.forward_endpoint_a6_hex.clone(),
            endpoint_generator_x_hex: result.forward_generator_x_hex.clone(),
            endpoint_generator_y_hex: result.forward_generator_y_hex.clone(),
            subgroup_order_hex: SUBGROUP_ORDER_HEX.into(),
            source_certificate: RETAINED_CERTIFICATE_PATH.into(),
            source_certificate_sha256: RETAINED_CERTIFICATE_SHA256.into(),
        })
    }

    pub fn curves(&self) -> Result<(BinaryCurve, BinaryCurve), String> {
        let expected_source_equation = "y^2+xy=x^3+x^2+1 over GF(2^163)";
        let expected_endpoint_equation =
            format!("y^2+xy=x^3+x^2+0x{ENDPOINT_A6_HEX} over GF(2^163)");
        if self.schema != FIXTURE_SCHEMA
            || self.curve != "sect163k1"
            || self.map_degree != GAP_DEGREE
            || self.source_equation != expected_source_equation
            || self.endpoint_equation != expected_endpoint_equation
            || self.endpoint_a6_hex.to_ascii_lowercase() != ENDPOINT_A6_HEX
            || self.endpoint_generator_x_hex.to_ascii_lowercase() != RETAINED_GENERATOR_X_HEX
            || self.endpoint_generator_y_hex.to_ascii_lowercase() != RETAINED_GENERATOR_Y_HEX
            || self.subgroup_order_hex.to_ascii_lowercase() != SUBGROUP_ORDER_HEX
            || self.source_certificate != RETAINED_CERTIFICATE_PATH
            || self.source_certificate_sha256.to_ascii_lowercase() != RETAINED_CERTIFICATE_SHA256
        {
            return Err("fixture identity or fixed parameters differ".into());
        }
        let source = BinaryCurve::sect163k1();
        let endpoint_generator = BinaryPoint::Affine {
            x: F2mElement::from_hex(&self.endpoint_generator_x_hex, 163),
            y: F2mElement::from_hex(&self.endpoint_generator_y_hex, 163),
        };
        let mut endpoint = source.clone();
        endpoint.b = F2mElement::from_hex(&self.endpoint_a6_hex, 163);
        endpoint.generator = endpoint_generator;
        if !source.is_on_curve(&source.generator) || !endpoint.is_on_curve(&endpoint.generator) {
            return Err("source or endpoint generator is off its named curve".into());
        }
        let mut wrong_endpoint = endpoint.clone();
        wrong_endpoint.b = F2mElement::one(163);
        if wrong_endpoint.is_on_curve(&endpoint.generator) {
            return Err("wrong-b=1 endpoint mutation was not rejected".into());
        }
        Ok((source, endpoint))
    }

    pub fn validate_subgroup(&self) -> Result<(), String> {
        let (source, endpoint) = self.curves()?;
        let order = BigUint::parse_bytes(self.subgroup_order_hex.as_bytes(), 16)
            .ok_or("invalid subgroup order hex")?;
        if scalar_mul(&source, &source.generator, &order) != BinaryPoint::Infinity
            || scalar_mul(&endpoint, &endpoint.generator, &order) != BinaryPoint::Infinity
        {
            return Err("source or endpoint generator was not killed by subgroup order".into());
        }
        Ok(())
    }
}

fn unique_base_field_x(endpoint_a6_hex: &str, y_hex: &str) -> Result<F2mElement, String> {
    const M: u32 = 163;
    let curve = BinaryCurve::sect163k1();
    let one = F2mElement::one(M);
    let y = F2mElement::from_hex(y_hex, M);
    let a6 = F2mElement::from_hex(endpoint_a6_hex, M);

    // At fixed y, y^2 + xy = x^3 + x^2 + a6 becomes
    // f(x) = x^3 + x^2 + y*x + (a6 + y^2).
    let constant = a6.add(&y.square(&curve.irreducible));
    let cubic = F2mPoly::from_coeffs(vec![constant, y, one.clone(), one], M);
    let x_poly = F2mPoly::x(M);
    let mut frobenius_x = x_poly.clone();
    for _ in 0..M {
        frobenius_x = frobenius_x.square_mod(&cubic, &curve.irreducible);
    }
    let base_field_roots = cubic.gcd(&frobenius_x.add(&x_poly), &curve.irreducible);
    if base_field_roots.degree() != Some(1) {
        return Err(format!(
            "retained generator y did not select exactly one base-field x: gcd degree {:?}",
            base_field_roots.degree()
        ));
    }
    let root = base_field_roots.coeff(0);
    if !cubic.eval(&root, &curve.irreducible).is_zero() {
        return Err("reconstructed endpoint x does not satisfy its defining cubic".into());
    }
    Ok(root)
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ScalarPanel {
    pub schema: String,
    pub study_id: String,
    pub master_seed_hex: String,
    pub derivation: String,
    pub scalars_hex: Vec<String>,
    pub rounds: usize,
    pub repetitions_per_trial: usize,
    pub arm_order_by_round: Vec<Vec<ScalarArm>>,
}

impl ScalarPanel {
    pub fn validate(&self) -> Result<Vec<BigUint>, String> {
        if self.schema != PANEL_SCHEMA || self.rounds < 5 || self.repetitions_per_trial == 0 {
            return Err("panel schema, rounds or repetition count is invalid".into());
        }
        if self.arm_order_by_round.len() != self.rounds {
            return Err("one arm order is required for every round".into());
        }
        let required = ScalarArm::ALL;
        for order in &self.arm_order_by_round {
            if order.len() != required.len()
                || required
                    .iter()
                    .any(|arm| order.iter().filter(|seen| *seen == arm).count() != 1)
            {
                return Err("every round must contain every arm exactly once".into());
            }
        }
        let subgroup_order = BigUint::parse_bytes(SUBGROUP_ORDER_HEX.as_bytes(), 16).unwrap();
        let mut out = Vec::with_capacity(self.scalars_hex.len());
        for scalar in &self.scalars_hex {
            let value = BigUint::parse_bytes(scalar.as_bytes(), 16)
                .ok_or_else(|| format!("invalid scalar hex: {scalar}"))?;
            if value.is_zero() || value >= subgroup_order {
                return Err(format!("scalar is outside 1..r-1: {scalar}"));
            }
            out.push(value);
        }
        if out.is_empty() {
            return Err("scalar panel is empty".into());
        }
        Ok(out)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum ScalarArm {
    SourceLdA,
    SourceLdB,
    IdentityIsomorphismNull,
    SourceTauNaf,
    EndpointLd,
}

impl ScalarArm {
    pub const ALL: [Self; 5] = [
        Self::SourceLdA,
        Self::SourceLdB,
        Self::IdentityIsomorphismNull,
        Self::SourceTauNaf,
        Self::EndpointLd,
    ];
}

#[derive(Clone, Debug)]
pub struct CostContext {
    source: BinaryCurve,
    endpoint: BinaryCurve,
    tau_orbit: Vec<BinaryPoint>,
    tau_neg_orbit: Vec<BinaryPoint>,
}

impl CostContext {
    pub fn new(fixture: &EndpointFixture) -> Result<Self, String> {
        let (source, endpoint) = fixture.curves()?;
        let mut tau_orbit = Vec::with_capacity(163);
        let mut current = source.generator.clone();
        for _ in 0..163 {
            tau_orbit.push(current.clone());
            current = square_point(&source, &current);
        }
        if current != source.generator {
            return Err("the 163-step coordinate-squaring orbit did not close".into());
        }
        let tau_neg_orbit = tau_orbit.iter().map(point_neg).collect();
        Ok(Self {
            source,
            endpoint,
            tau_orbit,
            tau_neg_orbit,
        })
    }

    pub fn execute(&self, arm: ScalarArm, scalar: &BigUint) -> BinaryPoint {
        match arm {
            ScalarArm::SourceLdA | ScalarArm::SourceLdB | ScalarArm::IdentityIsomorphismNull => {
                scalar_mul(&self.source, &self.source.generator, scalar)
            }
            ScalarArm::SourceTauNaf => self.tau_mul(scalar),
            ScalarArm::EndpointLd => scalar_mul(&self.endpoint, &self.endpoint.generator, scalar),
        }
    }

    pub fn execute_counted(&self, arm: ScalarArm, scalar: &BigUint) -> ArmObservation {
        let tally = OperationTally::begin();
        let point = self.execute(arm, scalar);
        let operations = tally.finish();
        let curve = if arm == ScalarArm::EndpointLd {
            &self.endpoint
        } else {
            &self.source
        };
        ArmObservation {
            arm,
            scalar_hex: scalar.to_str_radix(16),
            point: point_hex(&point),
            on_curve: curve.is_on_curve(&point),
            base_field_operations: operations,
        }
    }

    pub fn cross_check(&self, scalar: &BigUint) -> Result<(), String> {
        let source = self.execute(ScalarArm::SourceLdA, scalar);
        if self.execute(ScalarArm::SourceLdB, scalar) != source
            || self.execute(ScalarArm::IdentityIsomorphismNull, scalar) != source
            || self.execute(ScalarArm::SourceTauNaf, scalar) != source
        {
            return Err(format!(
                "source arms disagree for scalar {}",
                scalar.to_str_radix(16)
            ));
        }
        let endpoint = self.execute(ScalarArm::EndpointLd, scalar);
        if !self.source.is_on_curve(&source) || !self.endpoint.is_on_curve(&endpoint) {
            return Err("an arm returned an off-curve point".into());
        }
        Ok(())
    }

    fn tau_mul(&self, scalar: &BigUint) -> BinaryPoint {
        let digits = tau_naf_big(scalar, 1);
        let mut accumulator = BinaryPoint::Infinity;
        for (index, digit) in digits.into_iter().enumerate() {
            let point = match digit {
                1 => &self.tau_orbit[index % self.tau_orbit.len()],
                -1 => &self.tau_neg_orbit[index % self.tau_neg_orbit.len()],
                0 => continue,
                _ => unreachable!("tau NAF digit"),
            };
            accumulator = point_add(&self.source, &accumulator, point);
        }
        accumulator
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct ArmObservation {
    pub arm: ScalarArm,
    pub scalar_hex: String,
    pub point: PointHex,
    pub on_curve: bool,
    pub base_field_operations: BTreeMap<String, u64>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct PointHex {
    pub infinity: bool,
    pub x_hex: Option<String>,
    pub y_hex: Option<String>,
}

fn point_hex(point: &BinaryPoint) -> PointHex {
    match point {
        BinaryPoint::Infinity => PointHex {
            infinity: true,
            x_hex: None,
            y_hex: None,
        },
        BinaryPoint::Affine { x, y } => PointHex {
            infinity: false,
            x_hex: Some(x.to_biguint().to_str_radix(16)),
            y_hex: Some(y.to_biguint().to_str_radix(16)),
        },
    }
}

fn square_point(curve: &BinaryCurve, point: &BinaryPoint) -> BinaryPoint {
    match point {
        BinaryPoint::Infinity => BinaryPoint::Infinity,
        BinaryPoint::Affine { x, y } => BinaryPoint::Affine {
            x: x.square(&curve.irreducible),
            y: y.square(&curve.irreducible),
        },
    }
}

/// Solinas' tau-adic NAF over arbitrary public scalar widths.  For K-163,
/// `mu=1` and `tau^2-mu*tau+2=0`.
pub fn tau_naf_big(scalar: &BigUint, mu: i8) -> Vec<i8> {
    assert!(mu == 1 || mu == -1, "mu must be +/-1");
    let mut r0 = BigInt::from(scalar.clone());
    let mut r1 = BigInt::zero();
    let one = BigInt::one();
    let two = BigInt::from(2u8);
    let four = BigInt::from(4u8);
    let mut out = Vec::new();
    while !r0.is_zero() || !r1.is_zero() {
        let digit = if (&r0 & &one) == one {
            let residue = ((&r0 - &two * &r1) % &four + &four) % &four;
            let value = if residue == one { 1 } else { -1 };
            r0 -= value;
            value
        } else {
            0
        };
        out.push(digit);
        let half = &r0 / &two;
        let next0 = &r1 + BigInt::from(mu) * &half;
        r1 = -half;
        r0 = next0;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arbitrary_width_tau_naf_matches_the_existing_small_recode() {
        for scalar in [1u64, 2, 3, GAP_DEGREE, 12_345_678, u32::MAX as u64] {
            assert_eq!(
                tau_naf_big(&BigUint::from(scalar), 1),
                crate::cryptanalysis::ic_boundary::tau_naf(scalar, 1)
            );
        }
    }

    #[test]
    fn panel_rejects_missing_or_duplicated_arms() {
        let mut panel = ScalarPanel {
            schema: PANEL_SCHEMA.into(),
            study_id: "test".into(),
            master_seed_hex: "00".repeat(32),
            derivation: "test only".into(),
            scalars_hex: vec!["1".into()],
            rounds: 5,
            repetitions_per_trial: 1,
            arm_order_by_round: vec![ScalarArm::ALL.to_vec(); 5],
        };
        assert!(panel.validate().is_ok());
        panel.arm_order_by_round[0][0] = ScalarArm::EndpointLd;
        assert!(panel.validate().is_err());
    }

    #[test]
    fn retained_certificate_derives_a_unique_checked_endpoint_fixture() {
        let fixture = EndpointFixture::from_retained_certificate().unwrap();
        assert_eq!(
            fixture.source_certificate_sha256,
            RETAINED_CERTIFICATE_SHA256
        );
        assert_eq!(fixture.endpoint_generator_x_hex, RETAINED_GENERATOR_X_HEX);
        fixture.curves().unwrap();
        fixture.validate_subgroup().unwrap();
    }

    #[test]
    fn retained_certificate_digest_and_field_mutations_are_rejected() {
        let mut changed_bytes = RETAINED_CERTIFICATE_BYTES.to_vec();
        changed_bytes[0] ^= 1;
        assert!(EndpointFixture::from_retained_certificate_bytes(
            &changed_bytes,
            RETAINED_CERTIFICATE_SHA256
        )
        .unwrap_err()
        .contains("digest mismatch"));

        let mut certificate: RetainedForwardDualCertificate =
            serde_json::from_slice(RETAINED_CERTIFICATE_BYTES).unwrap();
        certificate.forward_generator_y_hex = "1".into();
        assert!(EndpointFixture::from_retained_certificate_fields(&certificate).is_err());

        let mut certificate: RetainedForwardDualCertificate =
            serde_json::from_slice(RETAINED_CERTIFICATE_BYTES).unwrap();
        certificate.forward_dual_composition_signed_matches_degree = false;
        assert!(EndpointFixture::from_retained_certificate_fields(&certificate).is_err());
    }

    #[test]
    fn serialized_fixture_identity_mutations_are_rejected() {
        let fixture = EndpointFixture::from_retained_certificate().unwrap();
        for changed in [
            EndpointFixture {
                source_certificate_sha256: "00".repeat(32),
                ..fixture.clone()
            },
            EndpointFixture {
                endpoint_generator_x_hex: "1".into(),
                ..fixture.clone()
            },
            EndpointFixture {
                endpoint_generator_y_hex: "1".into(),
                ..fixture.clone()
            },
        ] {
            assert!(changed.curves().is_err());
        }
    }
}

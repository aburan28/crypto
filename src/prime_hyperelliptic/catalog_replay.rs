//! Exact catalog binding and named-subgroup replay for direct prime-field
//! quadratic covers.
//!
//! This module deliberately stops at the typed catalog boundary.  It does not
//! reconstruct EC1 or curve-UID hashes; callers must establish those exact
//! identity joins before passing a representation here.

use super::{
    prime_proof_status, PrimeEllipticPointP, PrimeProofStatus, PrimePullPushCertificate,
    PrimeQuadraticCoverP, PrimeSubgroupTransferStatus,
};
use num_bigint::BigUint;
use num_traits::Zero;
use serde_json::Value;

/// A structured catalog failure shared by every direct-prime consumer.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CatalogReplayFailure {
    pub status: &'static str,
    pub obligation: &'static str,
    pub reason: String,
}

impl CatalogReplayFailure {
    pub fn invalid_named_subgroup_data(obligation: &'static str, reason: String) -> Self {
        Self {
            status: "failed_invalid_named_subgroup_data",
            obligation,
            reason,
        }
    }

    pub fn invalid_target_generator(reason: String) -> Self {
        Self {
            status: "failed_invalid_target_generator",
            obligation: "target_generator_membership",
            reason,
        }
    }

    pub fn composite_field() -> Self {
        Self::invalid_named_subgroup_data(
            "deterministic_primality",
            "field modulus is composite".to_string(),
        )
    }

    pub fn unsupported_kernel_intersection(reason: String) -> Self {
        Self {
            status: "unsupported_kernel_intersection",
            obligation: "kernel_intersection",
            reason,
        }
    }

    pub fn transfer_arithmetic(obligation: &'static str, reason: String) -> Self {
        Self {
            status: "failed_transfer_arithmetic",
            obligation,
            reason,
        }
    }
}

/// Canonically bound direct-prime named-subgroup input.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DirectPrimeNamedSubgroupBinding {
    pub ec1: String,
    pub curve_uid: String,
    pub generator: PrimeEllipticPointP,
    pub annihilator: BigUint,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DirectPrimeFiberKind {
    OrdinaryDegreeTwo,
    RamifiedRepeatedSupport,
}

impl DirectPrimeFiberKind {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::OrdinaryDegreeTwo => "ordinary_degree_two_fiber",
            Self::RamifiedRepeatedSupport => "ramified_repeated_support",
        }
    }
}

/// Complete named-generator replay witness returned independently of either
/// binary's JSON schema.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DirectPrimeReplayCertificate {
    pub binding: DirectPrimeNamedSubgroupBinding,
    pub field_modulus: BigUint,
    pub pull_push: PrimePullPushCertificate,
    pub degree_inverse_mod_annihilator: BigUint,
    pub recovered_generator: PrimeEllipticPointP,
    pub fiber_kind: DirectPrimeFiberKind,
}

/// Admission result before cover arithmetic.  In particular, a composite
/// declared annihilator is distinct from a missing deterministic proof.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DirectPrimeAdmission {
    Proved,
    CompositeField,
    CompositeAnnihilator,
    UnsupportedWithoutPrimalityCertificate,
}

/// High-level result used by catalog consumers.  Exact-order evidence remains
/// conditional on the proved-prime annihilator and the checked nonidentity and
/// annihilation witnesses retained in the successful certificate.
#[derive(Debug, Clone, PartialEq, Eq)]
// Keep the public certificate shape stable; consumers inspect it by value.
#[allow(clippy::large_enum_variant)]
pub enum DirectPrimeNamedSubgroupAssessment {
    Supported(DirectPrimeReplayCertificate),
    UnsupportedNonprimeOrder(DirectPrimeNamedSubgroupBinding),
    UnsupportedWithoutPrimalityCertificate(DirectPrimeNamedSubgroupBinding),
    UnsupportedKernelIntersection {
        binding: DirectPrimeNamedSubgroupBinding,
        failure: CatalogReplayFailure,
    },
    Failed(CatalogReplayFailure),
}

/// Parse an unsigned decimal or lower-case `0x` integer with no redundant
/// leading zeroes.
pub fn parse_catalog_unsigned(value: &str) -> Result<BigUint, String> {
    let (digits, radix) = value
        .strip_prefix("0x")
        .map_or((value, 10), |digits| (digits, 16));
    if digits.is_empty()
        || (digits.len() > 1 && digits.starts_with('0'))
        || !digits.bytes().all(|byte| match radix {
            10 => byte.is_ascii_digit(),
            16 => byte.is_ascii_hexdigit() && !byte.is_ascii_uppercase(),
            _ => false,
        })
    {
        return Err(format!("noncanonical unsigned integer `{value}`"));
    }
    BigUint::parse_bytes(digits.as_bytes(), radix)
        .ok_or_else(|| format!("invalid unsigned integer `{value}`"))
}

pub fn representation_ids(representation: &Value) -> Result<(&str, &str), String> {
    let ec1 = representation["ec1"]
        .as_str()
        .ok_or_else(|| "odd representation lacks EC1".to_string())?;
    let curve_uid = representation["curve_uid"]
        .as_str()
        .ok_or_else(|| format!("{ec1}: odd representation lacks curve_uid"))?;
    Ok((ec1, curve_uid))
}

pub fn declared_annihilator(
    representation: &Value,
    ec1: &str,
) -> Result<BigUint, CatalogReplayFailure> {
    let annihilator_text = representation["curve"]["subgroup_order"]
        .as_str()
        .ok_or_else(|| {
            CatalogReplayFailure::invalid_named_subgroup_data(
                "subgroup_order_encoding",
                format!("{ec1}: representation lacks a decimal subgroup order"),
            )
        })?;
    if annihilator_text.starts_with("0x") {
        return Err(CatalogReplayFailure::invalid_named_subgroup_data(
            "subgroup_order_encoding",
            format!("{ec1}: subgroup order must use canonical decimal encoding"),
        ));
    }
    let annihilator = parse_catalog_unsigned(annihilator_text).map_err(|reason| {
        CatalogReplayFailure::invalid_named_subgroup_data(
            "subgroup_order_encoding",
            format!("{ec1}: invalid subgroup order: {reason}"),
        )
    })?;
    if annihilator.is_zero() {
        return Err(CatalogReplayFailure::invalid_named_subgroup_data(
            "subgroup_order_encoding",
            format!("{ec1}: subgroup order is zero"),
        ));
    }
    Ok(annihilator)
}

pub fn parse_hex_coordinate(
    value: &Value,
    ec1: &str,
    coordinate: &str,
) -> Result<BigUint, CatalogReplayFailure> {
    let text = value.as_str().ok_or_else(|| {
        CatalogReplayFailure::invalid_target_generator(format!(
            "{ec1}: generator {coordinate} is not a string"
        ))
    })?;
    if !text.starts_with("0x") {
        return Err(CatalogReplayFailure::invalid_target_generator(format!(
            "{ec1}: generator {coordinate} does not use canonical hexadecimal encoding"
        )));
    }
    parse_catalog_unsigned(text).map_err(|reason| {
        CatalogReplayFailure::invalid_target_generator(format!(
            "{ec1}: invalid generator {coordinate}: {reason}"
        ))
    })
}

/// Bind the direct short-Weierstrass representation to the target field and
/// coefficients.  Exact EC1/UID reconstruction belongs to the caller.
pub fn bind_direct_prime_named_subgroup(
    representation: &Value,
    p: &BigUint,
    a: &BigUint,
    b: &BigUint,
) -> Result<DirectPrimeNamedSubgroupBinding, CatalogReplayFailure> {
    let (ec1, curve_uid) = representation_ids(representation).map_err(|reason| {
        CatalogReplayFailure::invalid_named_subgroup_data("exact_identity_join", reason)
    })?;
    if representation["field"]["representation"] != "prime"
        || representation["field"]["degree"] != 1
        || representation["field"]["element_encoding"] != "hex integer modulo the characteristic"
    {
        return Err(CatalogReplayFailure::invalid_named_subgroup_data(
            "target_field_representation",
            format!("{ec1}: unsupported direct-prime generator encoding"),
        ));
    }
    let characteristic = parse_catalog_unsigned(
        &representation["field"]["characteristic"].to_string(),
    )
    .map_err(|reason| {
        CatalogReplayFailure::invalid_named_subgroup_data(
            "target_field_binding",
            format!("{ec1}: invalid field characteristic: {reason}"),
        )
    })?;
    if &characteristic != p {
        return Err(CatalogReplayFailure::invalid_named_subgroup_data(
            "target_field_binding",
            format!("{ec1}: representation characteristic differs from target field"),
        ));
    }
    let coefficients = representation["curve"]["coefficients"]
        .as_array()
        .filter(|coefficients| coefficients.len() == 5)
        .ok_or_else(|| {
            CatalogReplayFailure::invalid_named_subgroup_data(
                "target_model_binding",
                format!("{ec1}: representation lacks five Weierstrass coefficients"),
            )
        })?;
    let coefficients = coefficients
        .iter()
        .map(|coefficient| parse_catalog_unsigned(&coefficient.to_string()))
        .collect::<Result<Vec<_>, _>>()
        .map_err(|reason| {
            CatalogReplayFailure::invalid_named_subgroup_data(
                "target_model_binding",
                format!("{ec1}: invalid Weierstrass coefficient: {reason}"),
            )
        })?;
    if representation["curve"]["model"] != "short Weierstrass"
        || coefficients[..3]
            .iter()
            .any(|coefficient| !coefficient.is_zero())
        || &coefficients[3] != a
        || &coefficients[4] != b
    {
        return Err(CatalogReplayFailure::invalid_named_subgroup_data(
            "target_model_binding",
            format!("{ec1}: representation curve coefficients differ from the linked target model"),
        ));
    }
    let coordinates = representation["curve"]["generator"]
        .as_array()
        .filter(|coordinates| coordinates.len() == 2)
        .ok_or_else(|| {
            CatalogReplayFailure::invalid_target_generator(format!(
                "{ec1}: representation lacks an affine generator pair"
            ))
        })?;
    let x = parse_hex_coordinate(&coordinates[0], ec1, "x")?;
    let y = parse_hex_coordinate(&coordinates[1], ec1, "y")?;
    if &x >= p || &y >= p {
        return Err(CatalogReplayFailure::invalid_target_generator(format!(
            "{ec1}: generator coordinate is not canonical"
        )));
    }
    let rhs = ((&x * &x % p) * &x + a * &x + b) % p;
    if &y * &y % p != rhs {
        return Err(CatalogReplayFailure::invalid_target_generator(format!(
            "{ec1}: generator is not on the recorded target curve"
        )));
    }
    Ok(DirectPrimeNamedSubgroupBinding {
        ec1: ec1.to_string(),
        curve_uid: curve_uid.to_string(),
        generator: PrimeEllipticPointP::Affine { x, y },
        annihilator: declared_annihilator(representation, ec1)?,
    })
}

pub fn classify_direct_prime_admission(
    field_modulus: &BigUint,
    annihilator: &BigUint,
) -> DirectPrimeAdmission {
    let field_status = prime_proof_status(field_modulus);
    let order_status = prime_proof_status(annihilator);
    if field_status == PrimeProofStatus::Composite {
        DirectPrimeAdmission::CompositeField
    } else if order_status == PrimeProofStatus::Composite {
        DirectPrimeAdmission::CompositeAnnihilator
    } else if !proved(field_status) || !proved(order_status) {
        DirectPrimeAdmission::UnsupportedWithoutPrimalityCertificate
    } else {
        DirectPrimeAdmission::Proved
    }
}

fn proved(status: PrimeProofStatus) -> bool {
    matches!(
        status,
        PrimeProofStatus::ProvedU64 | PrimeProofStatus::ProvedPsi13
    )
}

/// Replay the named-generator transfer after field/order admission.
pub fn replay_direct_prime_named_subgroup(
    cover: &PrimeQuadraticCoverP,
    binding: &DirectPrimeNamedSubgroupBinding,
) -> Result<DirectPrimeReplayCertificate, CatalogReplayFailure> {
    let ec1 = &binding.ec1;
    if cover
        .checked_target_scalar_mul(&binding.generator, &binding.annihilator)
        .map_err(|error| {
            CatalogReplayFailure::transfer_arithmetic(
                "annihilator_kills_target_generator",
                format!("{ec1}: target scalar multiplication: {error}"),
            )
        })?
        != PrimeEllipticPointP::Infinity
    {
        return Err(CatalogReplayFailure::invalid_named_subgroup_data(
            "annihilator_kills_target_generator",
            format!("{ec1}: annihilator does not kill the target generator"),
        ));
    }
    if !binding.annihilator.bit(0) {
        return Err(CatalogReplayFailure::unsupported_kernel_intersection(
            format!("{ec1}: exact-order subgroup is not coprime to map degree two"),
        ));
    }
    let composition = cover
        .pull_push_composition_certificate(&binding.generator)
        .map_err(|error| {
            CatalogReplayFailure::transfer_arithmetic(
                "pull_push_composition",
                format!("{ec1}: pull-push certificate: {error}"),
            )
        })?;
    if !composition.identity_holds {
        return Err(CatalogReplayFailure::transfer_arithmetic(
            "pull_push_composition",
            format!("{ec1}: pull-push composition identity failed"),
        ));
    }
    if composition.pullback.is_identity() {
        return Err(CatalogReplayFailure::transfer_arithmetic(
            "pullback_nonidentity",
            format!("{ec1}: nonidentity generator has identity pullback"),
        ));
    }
    if !composition
        .pullback
        .checked_scalar_mul(&binding.annihilator, cover.source_curve())
        .map_err(|error| {
            CatalogReplayFailure::transfer_arithmetic(
                "annihilator_kills_pullback",
                format!("{ec1}: pullback scalar multiplication: {error}"),
            )
        })?
        .is_identity()
    {
        return Err(CatalogReplayFailure::transfer_arithmetic(
            "annihilator_kills_pullback",
            format!("{ec1}: annihilator does not kill the pullback"),
        ));
    }
    let degree_inverse = match cover
        .subgroup_transfer_status(&binding.annihilator)
        .map_err(|error| {
            CatalogReplayFailure::transfer_arithmetic(
                "kernel_intersection",
                format!("{ec1}: subgroup classification: {error}"),
            )
        })? {
        PrimeSubgroupTransferStatus::InjectiveIfExactSubgroupOrder {
            degree_inverse_mod_order,
            ..
        } => degree_inverse_mod_order,
        PrimeSubgroupTransferStatus::KernelIntersectionUnresolved { common_factor, .. } => {
            return Err(CatalogReplayFailure::unsupported_kernel_intersection(
                format!(
                    "{ec1}: map-degree kernel intersection remains unresolved (gcd={common_factor})"
                ),
            ));
        }
    };
    let recovered = cover
        .checked_target_scalar_mul(&composition.pushforward, &degree_inverse)
        .map_err(|error| {
            CatalogReplayFailure::transfer_arithmetic(
                "degree_inverse_recovery",
                format!("{ec1}: inverse-degree recovery: {error}"),
            )
        })?;
    if recovered != binding.generator {
        return Err(CatalogReplayFailure::transfer_arithmetic(
            "degree_inverse_recovery",
            format!("{ec1}: inverse-degree recovery did not recover generator"),
        ));
    }
    let fiber_kind = match &binding.generator {
        PrimeEllipticPointP::Affine { x, .. } if x == cover.shift() => {
            DirectPrimeFiberKind::RamifiedRepeatedSupport
        }
        _ => DirectPrimeFiberKind::OrdinaryDegreeTwo,
    };
    Ok(DirectPrimeReplayCertificate {
        binding: binding.clone(),
        field_modulus: cover.modulus().clone(),
        pull_push: composition,
        degree_inverse_mod_annihilator: degree_inverse,
        recovered_generator: recovered,
        fiber_kind,
    })
}

/// Bind, classify, and replay one direct-prime named-subgroup representation.
pub fn assess_direct_prime_named_subgroup(
    cover: Option<&PrimeQuadraticCoverP>,
    representation: &Value,
    p: &BigUint,
    a: &BigUint,
    b: &BigUint,
) -> DirectPrimeNamedSubgroupAssessment {
    let binding = match bind_direct_prime_named_subgroup(representation, p, a, b) {
        Ok(binding) => binding,
        Err(failure) => return DirectPrimeNamedSubgroupAssessment::Failed(failure),
    };
    match classify_direct_prime_admission(p, &binding.annihilator) {
        DirectPrimeAdmission::CompositeField => {
            DirectPrimeNamedSubgroupAssessment::Failed(CatalogReplayFailure::composite_field())
        }
        DirectPrimeAdmission::CompositeAnnihilator => {
            DirectPrimeNamedSubgroupAssessment::UnsupportedNonprimeOrder(binding)
        }
        DirectPrimeAdmission::UnsupportedWithoutPrimalityCertificate => {
            DirectPrimeNamedSubgroupAssessment::UnsupportedWithoutPrimalityCertificate(binding)
        }
        DirectPrimeAdmission::Proved => {
            let Some(cover) = cover else {
                return DirectPrimeNamedSubgroupAssessment::Failed(
                    CatalogReplayFailure::transfer_arithmetic(
                        "source_cover_reconstruction",
                        format!(
                            "{}: admitted field lacks a checked runtime cover",
                            binding.ec1
                        ),
                    ),
                );
            };
            if cover.modulus() != p || cover.target_a() != a || cover.target_b() != b {
                return DirectPrimeNamedSubgroupAssessment::Failed(
                    CatalogReplayFailure::transfer_arithmetic(
                        "source_target_binding",
                        format!(
                            "{}: checked runtime cover target differs from the admitted catalog model",
                            binding.ec1
                        ),
                    ),
                );
            }
            match replay_direct_prime_named_subgroup(cover, &binding) {
                Ok(certificate) => DirectPrimeNamedSubgroupAssessment::Supported(certificate),
                Err(failure) if failure.status == "unsupported_kernel_intersection" => {
                    DirectPrimeNamedSubgroupAssessment::UnsupportedKernelIntersection {
                        binding,
                        failure,
                    }
                }
                Err(failure) => DirectPrimeNamedSubgroupAssessment::Failed(failure),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_traits::One;
    use serde_json::json;

    fn representation(generator: [&str; 2], order: &str) -> Value {
        json!({
            "ec1": "EC1P3Cfphe20cb33f3186",
            "curve_uid": "urn:ec-record:1:sha256:e20cb33f3186b70438ea6cbb73835323433b59250ccc521360aa8328a31c296c",
            "field": {
                "characteristic": 5,
                "degree": 1,
                "element_encoding": "hex integer modulo the characteristic",
                "representation": "prime"
            },
            "curve": {
                "model": "short Weierstrass",
                "coefficients": [0, 0, 0, 0, 1],
                "generator": generator,
                "subgroup_order": order
            }
        })
    }

    #[test]
    fn canonical_unsigned_parser_rejects_ambiguous_encodings() {
        assert_eq!(parse_catalog_unsigned("17").unwrap(), BigUint::from(17u32));
        assert_eq!(
            parse_catalog_unsigned("0x11").unwrap(),
            BigUint::from(17u32)
        );
        for bad in ["", "017", "0x", "0x01", "0X11", "0xAB", "-1"] {
            assert!(parse_catalog_unsigned(bad).is_err(), "accepted {bad}");
        }
    }

    #[test]
    fn direct_five_order_three_assessment_retains_repeated_support() {
        let p = BigUint::from(5u32);
        let a = BigUint::zero();
        let b = BigUint::one();
        let cover = PrimeQuadraticCoverP::try_new(p.clone(), a.clone(), b.clone(), BigUint::zero())
            .unwrap();
        let assessment = assess_direct_prime_named_subgroup(
            Some(&cover),
            &representation(["0x0", "0x1"], "3"),
            &p,
            &a,
            &b,
        );
        let DirectPrimeNamedSubgroupAssessment::Supported(certificate) = assessment else {
            panic!("expected supported assessment");
        };
        assert_eq!(
            certificate.fiber_kind,
            DirectPrimeFiberKind::RamifiedRepeatedSupport
        );
        assert_eq!(
            certificate.degree_inverse_mod_annihilator,
            BigUint::from(2u32)
        );
        assert_eq!(
            certificate.recovered_generator,
            certificate.binding.generator
        );
        assert!(certificate.pull_push.identity_holds);
    }

    #[test]
    fn binding_and_admission_fail_closed() {
        let p = BigUint::from(5u32);
        let a = BigUint::zero();
        let b = BigUint::one();
        let changed = representation(["0x0", "0x0"], "3");
        let failure = bind_direct_prime_named_subgroup(&changed, &p, &a, &b).unwrap_err();
        assert_eq!(failure.status, "failed_invalid_target_generator");

        assert_eq!(
            classify_direct_prime_admission(&p, &BigUint::from(9u32)),
            DirectPrimeAdmission::CompositeAnnihilator
        );
        assert_eq!(
            classify_direct_prime_admission(&BigUint::from(9u32), &BigUint::from(3u32)),
            DirectPrimeAdmission::CompositeField
        );
        let wide_unproved = (BigUint::one() << 127usize) - BigUint::one();
        assert_eq!(
            classify_direct_prime_admission(&wide_unproved, &BigUint::from(3u32)),
            DirectPrimeAdmission::UnsupportedWithoutPrimalityCertificate
        );
    }

    #[test]
    fn exact_order_two_is_structured_kernel_unsupported() {
        let p = BigUint::from(5u32);
        let a = BigUint::one();
        let b = BigUint::zero();
        let cover =
            PrimeQuadraticCoverP::try_new(p.clone(), a.clone(), b.clone(), BigUint::one()).unwrap();
        let mut order_two = representation(["0x0", "0x0"], "2");
        order_two["curve"]["coefficients"] = json!([0, 0, 0, 1, 0]);
        let assessment = assess_direct_prime_named_subgroup(Some(&cover), &order_two, &p, &a, &b);
        let DirectPrimeNamedSubgroupAssessment::UnsupportedKernelIntersection { failure, .. } =
            assessment
        else {
            panic!("expected kernel-intersection disposition");
        };
        assert_eq!(failure.status, "unsupported_kernel_intersection");
        assert!(failure.reason.contains("exact-order subgroup"));
    }

    #[test]
    fn assessment_rejects_a_cover_for_a_different_target_field() {
        let p = BigUint::from(5u32);
        let a = BigUint::zero();
        let b = BigUint::one();
        let wrong_cover = PrimeQuadraticCoverP::try_new(
            BigUint::from(7u32),
            a.clone(),
            b.clone(),
            BigUint::zero(),
        )
        .unwrap();
        let assessment = assess_direct_prime_named_subgroup(
            Some(&wrong_cover),
            &representation(["0x0", "0x1"], "3"),
            &p,
            &a,
            &b,
        );
        let DirectPrimeNamedSubgroupAssessment::Failed(failure) = assessment else {
            panic!("expected mismatched cover target to fail");
        };
        assert_eq!(failure.status, "failed_transfer_arithmetic");
        assert_eq!(failure.obligation, "source_target_binding");
    }
}

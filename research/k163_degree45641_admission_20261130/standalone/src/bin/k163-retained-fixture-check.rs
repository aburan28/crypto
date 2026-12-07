//! Small, source-exact checker for the retained K-163 endpoint fixture.
//!
//! This avoids linking the repository's monolithic test library. It imports
//! the same native field, polynomial and curve implementations directly,
//! binds the retained certificate digest, and checks the reconstructed point.

use num_bigint::BigUint;
use serde_json::json;
use sha2::{Digest, Sha256};

#[path = "../../../../../src/binary_ecc/f2m.rs"]
mod f2m;
#[path = "../../../../../src/binary_ecc/operation_tally.rs"]
mod operation_tally;
#[path = "../../../../../src/binary_ecc/poly_f2m.rs"]
mod poly_f2m;

// Compatibility shims for imports used by the source-exact modules.
mod binary_ecc {
    pub mod f2m {
        pub use crate::f2m::*;
    }

    pub mod operation_tally {
        pub use crate::operation_tally::*;
    }
}

use f2m::{F2mElement, IrreduciblePoly};
use poly_f2m::F2mPoly;

const CERTIFICATE_BYTES: &[u8] = include_bytes!("../../evidence/forward-dual.json");
const CERTIFICATE_SHA256: &str = "d0b2049ae4aa7f2217cb0f5d0f27f187a6398cb040c7c5cbe4731823a2437523";
const ENDPOINT_A6_HEX: &str = "7b575404640ce600978ba371e5885cb908ded72c4";
const GENERATOR_X_HEX: &str = "457fab51168db11117dc1614ced7e56c07ba0d957";
const GENERATOR_Y_HEX: &str = "7af3d03e5a17674b26b18daf51dbdc3094301257b";
const SUBGROUP_ORDER_HEX: &str = "4000000000000000000020108a2e0cc0d99f8a5ef";

#[derive(Debug)]
struct Check {
    x_hex: String,
    unique_base_field_x: bool,
    on_endpoint: bool,
    rejects_wrong_b1_model: bool,
    subgroup_order_preserved: bool,
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum Point {
    Infinity,
    Affine { x: F2mElement, y: F2mElement },
}

struct Curve {
    irreducible: IrreduciblePoly,
    a: F2mElement,
    b: F2mElement,
}

fn is_on_curve(curve: &Curve, point: &Point) -> bool {
    let Point::Affine { x, y } = point else {
        return true;
    };
    let irr = &curve.irreducible;
    let lhs = y.square(irr).add(&x.mul(y, irr));
    let x_squared = x.square(irr);
    let rhs = x_squared
        .mul(x, irr)
        .add(&curve.a.mul(&x_squared, irr))
        .add(&curve.b);
    lhs == rhs
}

fn point_double(curve: &Curve, point: &Point) -> Point {
    let Point::Affine { x, y } = point else {
        return Point::Infinity;
    };
    if x.is_zero() {
        return Point::Infinity;
    }
    let irr = &curve.irreducible;
    let lambda = x.add(&y.mul(&x.flt_inverse(irr).expect("nonzero x"), irr));
    let x3 = lambda.square(irr).add(&lambda).add(&curve.a);
    let y3 = x
        .square(irr)
        .add(&lambda.add(&F2mElement::one(163)).mul(&x3, irr));
    Point::Affine { x: x3, y: y3 }
}

fn point_add(curve: &Curve, left: &Point, right: &Point) -> Point {
    match (left, right) {
        (Point::Infinity, point) | (point, Point::Infinity) => point.clone(),
        (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
            if x1 == x2 {
                if y1.add(y2) == *x1 {
                    return Point::Infinity;
                }
                return point_double(curve, left);
            }
            let irr = &curve.irreducible;
            let lambda = y1
                .add(y2)
                .mul(&x1.add(x2).flt_inverse(irr).expect("distinct x"), irr);
            let x3 = lambda
                .square(irr)
                .add(&lambda)
                .add(x1)
                .add(x2)
                .add(&curve.a);
            let y3 = lambda.mul(&x1.add(&x3), irr).add(&x3).add(y1);
            Point::Affine { x: x3, y: y3 }
        }
    }
}

fn scalar_mul(curve: &Curve, point: &Point, scalar: &BigUint) -> Point {
    let mut result = Point::Infinity;
    for bit in (0..scalar.bits()).rev() {
        result = point_double(curve, &result);
        if scalar.bit(bit) {
            result = point_add(curve, &result, point);
        }
    }
    result
}

fn require_bool(document: &serde_json::Value, name: &str) -> Result<(), String> {
    if document.get(name).and_then(serde_json::Value::as_bool) != Some(true) {
        return Err(format!("retained certificate gate {name} is not true"));
    }
    Ok(())
}

fn check_retained_fixture() -> Result<Check, String> {
    let observed_digest = format!("{:x}", Sha256::digest(CERTIFICATE_BYTES));
    if observed_digest != CERTIFICATE_SHA256 {
        return Err(format!("certificate digest mismatch: {observed_digest}"));
    }
    let document: serde_json::Value = serde_json::from_slice(CERTIFICATE_BYTES)
        .map_err(|error| format!("certificate JSON: {error}"))?;
    if document.get("schema").and_then(serde_json::Value::as_str)
        != Some("k163-degree45641-forward-dual-v1")
        || document.get("curve").and_then(serde_json::Value::as_str) != Some("sect163k1")
        || document.get("degree").and_then(serde_json::Value::as_u64) != Some(45_641)
        || document
            .get("forward_endpoint_a6_hex")
            .and_then(serde_json::Value::as_str)
            != Some(ENDPOINT_A6_HEX)
        || document
            .get("forward_generator_y_hex")
            .and_then(serde_json::Value::as_str)
            != Some(GENERATOR_Y_HEX)
        || document
            .get("dual_endpoint_a6_hex")
            .and_then(serde_json::Value::as_str)
            != Some("1")
    {
        return Err("retained certificate identity or fixed parameters differ".into());
    }
    for gate in [
        "dual_returns_to_source_model",
        "source_generator_forward_image_is_base_field",
        "dual_forward_composition_x_matches_degree",
        "forward_dual_composition_x_matches_degree",
        "forward_generator_is_on_endpoint",
        "forward_generator_rejects_wrong_source_endpoint",
        "dual_forward_composition_signed_matches_degree",
        "forward_dual_composition_signed_matches_degree",
        "subgroup_generator_order_preserved",
    ] {
        require_bool(&document, gate)?;
    }

    const M: u32 = 163;
    let source = Curve {
        irreducible: IrreduciblePoly::deg_163(),
        a: F2mElement::one(M),
        b: F2mElement::one(M),
    };
    let a6 = F2mElement::from_hex(ENDPOINT_A6_HEX, M);
    let y = F2mElement::from_hex(GENERATOR_Y_HEX, M);
    let cubic = F2mPoly::from_coeffs(
        vec![
            a6.add(&y.square(&source.irreducible)),
            y.clone(),
            F2mElement::one(M),
            F2mElement::one(M),
        ],
        M,
    );
    let x_poly = F2mPoly::x(M);
    let mut frobenius_x = x_poly.clone();
    for _ in 0..M {
        frobenius_x = frobenius_x.square_mod(&cubic, &source.irreducible);
    }
    let roots = cubic.gcd(&frobenius_x.add(&x_poly), &source.irreducible);
    if roots.degree() != Some(1) {
        return Err(format!(
            "base-field root gcd has degree {:?}, not one",
            roots.degree()
        ));
    }
    let x = roots.coeff(0);
    if !cubic.eval(&x, &source.irreducible).is_zero() {
        return Err("degree-one gcd constant is not a cubic root".into());
    }

    let generator = Point::Affine { x: x.clone(), y };
    let endpoint = Curve {
        irreducible: IrreduciblePoly::deg_163(),
        a: F2mElement::one(M),
        b: a6,
    };
    let on_endpoint = is_on_curve(&endpoint, &generator);
    let rejects_wrong_b1_model = !is_on_curve(&source, &generator);
    let order =
        BigUint::parse_bytes(SUBGROUP_ORDER_HEX.as_bytes(), 16).ok_or("invalid subgroup order")?;
    let subgroup_order_preserved = scalar_mul(&endpoint, &generator, &order) == Point::Infinity;
    if !on_endpoint || !rejects_wrong_b1_model || !subgroup_order_preserved {
        return Err("endpoint, wrong-model, or subgroup check failed".into());
    }

    Ok(Check {
        x_hex: x.to_biguint().to_str_radix(16),
        unique_base_field_x: true,
        on_endpoint,
        rejects_wrong_b1_model,
        subgroup_order_preserved,
    })
}

fn main() {
    let check = check_retained_fixture().unwrap_or_else(|error| {
        eprintln!("k163-retained-fixture-check: {error}");
        std::process::exit(1);
    });
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "schema": "k163-retained-endpoint-fixture-check-v1",
            "certificate_sha256": CERTIFICATE_SHA256,
            "endpoint_generator_x_hex": check.x_hex,
            "unique_base_field_x": check.unique_base_field_x,
            "on_endpoint": check.on_endpoint,
            "rejects_wrong_b1_model": check.rejects_wrong_b1_model,
            "subgroup_order_preserved": check.subgroup_order_preserved,
            "scope": "deterministic retained-certificate fixture extraction; no timing, ECDLP, or weakness result"
        }))
        .expect("serialize checker result")
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn retained_certificate_has_one_checked_endpoint_x() {
        let check = check_retained_fixture().unwrap();
        assert!(check.unique_base_field_x);
        assert!(check.on_endpoint);
        assert!(check.rejects_wrong_b1_model);
        assert!(check.subgroup_order_preserved);
        assert_eq!(check.x_hex, GENERATOR_X_HEX);
    }

    #[test]
    fn changed_certificate_bytes_fail_the_digest_gate() {
        let mut changed = CERTIFICATE_BYTES.to_vec();
        changed[0] ^= 1;
        assert_ne!(format!("{:x}", Sha256::digest(changed)), CERTIFICATE_SHA256);
    }
}

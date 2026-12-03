use std::fs;
use std::path::{Path, PathBuf};

use serde_json::Value;
use sha2::{Digest, Sha256};

const FORWARD_ENDPOINT: &str = "7b575404640ce600978ba371e5885cb908ded72c4";
const KERNEL_SUM: &str = "7e8ebeca048c24cc9fce0bd6e5c0947c75dc1cd50";
const RECOVERY_SCALAR: &str = "2df3a0667cccd1651742c675d44e79534fe888ce7";
const SOURCE_GENERATOR_X: &str = "2fe13c0537bbc11acaa07d793de4e6d5e5c94eee8";
const SOURCE_GENERATOR_Y: &str = "289070fb05d38ff58321f2e800536d538ccdaa3d9";
const FORWARD_IMAGE_COEFFICIENTS_SHA256: &str =
    "5fa6e67937b509ab53f5005cc151f54dbbf6c65176cfaef1e46c95b9893a8e89";
const POINT_EVALUATIONS_SHA256: &str =
    "2d36169076124c64edcfb5e30fdf514f7df2a7a9aa71211c0b067467ac77aa56";

fn require_bool(document: &Value, key: &str) -> Result<(), String> {
    match document.get(key).and_then(Value::as_bool) {
        Some(true) => Ok(()),
        Some(false) => Err(format!("{key} is false")),
        None => Err(format!("{key} is missing or not Boolean")),
    }
}

fn require_string(document: &Value, key: &str, expected: &str) -> Result<(), String> {
    match document.get(key).and_then(Value::as_str) {
        Some(actual) if actual == expected => Ok(()),
        Some(actual) => Err(format!("{key}: expected {expected}, got {actual}")),
        None => Err(format!("{key} is missing or not a string")),
    }
}

fn string_value<'a>(document: &'a Value, key: &str) -> Result<&'a str, String> {
    document
        .get(key)
        .and_then(Value::as_str)
        .ok_or_else(|| format!("{key} is missing or not a string"))
}

fn require_base_field_hex(document: &Value, key: &str) -> Result<(), String> {
    let value = string_value(document, key)?;
    if value.is_empty() || value.len() > 41 || !value.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err(format!("{key} is not a GF(2^163) hexadecimal mask"));
    }
    Ok(())
}

fn validate_point_evaluations(document: &Value) -> Result<(), String> {
    let evaluations = document
        .get("point_evaluations")
        .ok_or("point_evaluations is missing")?;
    let forward = evaluations
        .get("forward_generator")
        .ok_or("forward_generator evaluation is missing")?;
    let dual = evaluations
        .get("dual_forward")
        .ok_or("dual_forward evaluation is missing")?;
    let forward_dual = evaluations
        .get("forward_dual")
        .ok_or("forward_dual evaluation is missing")?;
    for (name, evaluation) in [
        ("forward_generator", forward),
        ("dual_forward", dual),
        ("forward_dual", forward_dual),
    ] {
        if evaluation.get("kernel_abscissae").and_then(Value::as_u64) != Some(22_820) {
            return Err(format!("{name} does not bind 22,820 kernel abscissae"));
        }
        for key in [
            "input_x_hex",
            "input_y_hex",
            "inverse_elementary_1_hex",
            "inverse_elementary_2_hex",
            "inverse_elementary_3_hex",
            "output_x_hex",
            "output_y_hex",
        ] {
            require_base_field_hex(evaluation, key)?;
        }
    }
    require_string(forward, "input_x_hex", SOURCE_GENERATOR_X)?;
    require_string(forward, "input_y_hex", SOURCE_GENERATOR_Y)?;
    require_string(
        forward,
        "output_x_hex",
        string_value(document, "forward_generator_x_hex")?,
    )?;
    require_string(
        forward,
        "output_y_hex",
        string_value(document, "forward_generator_y_hex")?,
    )?;
    require_string(dual, "input_x_hex", string_value(forward, "output_x_hex")?)?;
    require_string(dual, "input_y_hex", string_value(forward, "output_y_hex")?)?;
    require_string(
        forward_dual,
        "input_x_hex",
        string_value(dual, "output_x_hex")?,
    )?;
    require_string(
        forward_dual,
        "input_y_hex",
        string_value(dual, "output_y_hex")?,
    )?;
    let canonical = serde_json::to_vec(evaluations)
        .map_err(|error| format!("point_evaluations serialization failed: {error}"))?;
    let digest = format!("{:x}", Sha256::digest(&canonical));
    if digest != POINT_EVALUATIONS_SHA256 {
        return Err(format!("point_evaluations digest changed: {digest}"));
    }
    Ok(())
}

fn validate(document: &Value) -> Result<(), String> {
    let schema = string_value(document, "schema")?;
    if !matches!(
        schema,
        "k163-degree45641-forward-dual-v1" | "k163-degree45641-forward-dual-v2"
    ) {
        return Err(format!("unsupported schema {schema}"));
    }
    require_string(document, "curve", "sect163k1")?;
    if document.get("degree").and_then(Value::as_u64) != Some(45_641) {
        return Err("degree is not 45641".into());
    }
    if document
        .get("dual_kernel_abscissae")
        .and_then(Value::as_u64)
        != Some(22_820)
    {
        return Err("dual kernel does not contain 22,820 abscissae".into());
    }
    require_string(document, "forward_endpoint_a6_hex", FORWARD_ENDPOINT)?;
    require_string(document, "dual_kernel_sum_hex", KERNEL_SUM)?;
    require_string(document, "dual_endpoint_a6_hex", "1")?;
    require_string(document, "recovery_scalar_hex", RECOVERY_SCALAR)?;
    for key in [
        "tau_image_independent",
        "forward_image_exact_order_45641",
        "dual_kernel_sum_is_base_field",
        "dual_endpoint_is_base_field",
        "dual_returns_to_source_model",
        "source_generator_forward_image_is_base_field",
        "dual_forward_composition_x_matches_degree",
        "forward_dual_composition_x_matches_degree",
        "forward_generator_is_on_endpoint",
        "forward_generator_rejects_wrong_source_endpoint",
        "dual_forward_composition_signed_matches_degree",
        "forward_dual_composition_signed_matches_degree",
        "subgroup_generator_order_preserved",
        "known_scalar_transport_matches",
        "dual_target_matches_degree_multiple",
        "recovered_target_matches",
    ] {
        require_bool(document, key)?;
    }
    if document.get("known_scalar").and_then(Value::as_u64) != Some(12_345_678) {
        return Err("known scalar changed".into());
    }
    for key in [
        "base_field_adds",
        "base_field_muls",
        "base_field_squares",
        "elapsed_ns",
    ] {
        if document.get(key).and_then(Value::as_u64).unwrap_or(0) == 0 {
            return Err(format!("{key} must be positive"));
        }
    }
    let coefficients = document
        .get("forward_image_coefficients_hex")
        .and_then(Value::as_array)
        .ok_or("forward image coefficients are missing")?;
    if coefficients.len() != 20 {
        return Err("forward image must have 20 tower coefficients".into());
    }
    let joined = coefficients
        .iter()
        .map(|coefficient| {
            coefficient
                .as_str()
                .ok_or("forward image coefficient is not a string")
        })
        .collect::<Result<Vec<_>, _>>()?
        .join("\n")
        + "\n";
    let digest = format!("{:x}", Sha256::digest(joined.as_bytes()));
    if digest != FORWARD_IMAGE_COEFFICIENTS_SHA256 {
        return Err(format!(
            "forward image coefficient digest changed: {digest}"
        ));
    }
    if schema == "k163-degree45641-forward-dual-v2" {
        require_base_field_hex(document, "forward_generator_x_hex")?;
        validate_point_evaluations(document)?;
    }
    Ok(())
}

fn read_document(path: &Path) -> Result<Value, String> {
    let bytes = fs::read(path).map_err(|error| format!("{}: {error}", path.display()))?;
    serde_json::from_slice(&bytes).map_err(|error| format!("{}: {error}", path.display()))
}

fn main() {
    let mut arguments = std::env::args().skip(1).collect::<Vec<_>>();
    let self_test = matches!(arguments.first().map(String::as_str), Some("--self-test"));
    if self_test {
        arguments.remove(0);
    }
    let path: PathBuf = arguments
        .first()
        .map(PathBuf::from)
        .unwrap_or_else(|| std::process::exit(2));
    if arguments.len() != 1 {
        std::process::exit(2);
    }
    let document = read_document(&path).unwrap_or_else(|error| {
        eprintln!("FAIL: {error}");
        std::process::exit(1);
    });
    validate(&document).unwrap_or_else(|error| {
        eprintln!("FAIL: {error}");
        std::process::exit(1);
    });
    if self_test {
        let mut wrong_endpoint = document.clone();
        wrong_endpoint["forward_endpoint_a6_hex"] = Value::String("1".into());
        assert!(validate(&wrong_endpoint).is_err());
        let mut wrong_composition = document.clone();
        wrong_composition["dual_forward_composition_signed_matches_degree"] = Value::Bool(false);
        assert!(validate(&wrong_composition).is_err());
        let mut wrong_image = document.clone();
        wrong_image["forward_image_coefficients_hex"][0] = Value::String("0".into());
        assert!(validate(&wrong_image).is_err());
        if document.get("schema").and_then(Value::as_str)
            == Some("k163-degree45641-forward-dual-v2")
        {
            let mut wrong_chain = document.clone();
            wrong_chain["point_evaluations"]["dual_forward"]["input_x_hex"] =
                Value::String("1".into());
            assert!(validate(&wrong_chain).is_err());
            let mut wrong_aggregate = document.clone();
            wrong_aggregate["point_evaluations"]["forward_generator"]["inverse_elementary_1_hex"] =
                Value::String("1".into());
            assert!(validate(&wrong_aggregate).is_err());
        }
    }
    println!("PASS {}", path.display());
}

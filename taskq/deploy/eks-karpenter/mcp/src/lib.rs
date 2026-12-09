//! Structural launch checks shared by the MCP client and current task images.
//!
//! This is not measurement admission. ECBench still validates the complete
//! spec, curve panel, methods, diagnostic launch, L2, replay and A/A results.

use serde_json::Value;
use std::collections::BTreeSet;

fn policy(spec: &Value) -> Result<(), String> {
    let legacy = spec["schema"] == "ecbench.spec/v1";
    if !legacy && spec["schema"] != "ecbench.spec/v2" {
        return Err("unsupported benchmark schema; expected ecbench.spec/v1 or v2".into());
    }
    if legacy && spec.get("curve_policy").is_none() {
        return Ok(());
    }
    let p = spec["curve_policy"]
        .as_object()
        .ok_or("v2 requires an explicit curve_policy object")?;
    let mode = p.get("mode").and_then(Value::as_str).unwrap_or("");
    let allowed: &[&str] = match (legacy, mode) {
        (true, "legacy") | (false, "smoke") => &["mode"],
        (false, "diagnostic") => {
            if p.get("off_panel_reason")
                .and_then(Value::as_str)
                .is_none_or(|s| s.trim().len() < 12)
            {
                return Err("diagnostic curve_policy needs a substantive off_panel_reason".into());
            }
            &["mode", "off_panel_reason"]
        }
        (false, "phase") => {
            if p.get("phase")
                .and_then(Value::as_u64)
                .is_none_or(|n| n == 0 || n > u8::MAX as u64)
            {
                return Err("phase curve_policy requires a positive u8 phase".into());
            }
            for key in ["lane", "route"] {
                if let Some(value) = p.get(key) {
                    if key == "route" && value.is_null() {
                        continue;
                    }
                    if value.as_str().is_none_or(|s| s.trim().is_empty()) {
                        return Err(format!("curve_policy.{key} must be a nonempty string"));
                    }
                }
            }
            &["mode", "phase", "lane", "route"]
        }
        _ => return Err("curve_policy mode does not match the spec schema".into()),
    };
    if p.keys().any(|key| !allowed.contains(&key.as_str())) {
        return Err("unknown curve_policy field".into());
    }
    Ok(())
}

/// Check the launch contract without modifying the spec or running a solver.
pub fn validate_benchmark_spec(spec: &Value) -> Result<(), String> {
    policy(spec)?;
    if spec["measurement"]["isolation_required"] != "L2"
        || spec["measurement"]["rounds"].as_u64().unwrap_or(0) < 5
        || spec["measurement"]["warmup"].as_u64().unwrap_or(0) < 1
    {
        return Err("benchmark requires L2, >=5 integer rounds and >=1 integer warmup".into());
    }
    let arms = spec["arms"]
        .as_array()
        .ok_or("spec.arms must be an array")?;
    let mut names = BTreeSet::new();
    for arm in arms {
        let name = arm["name"].as_str().filter(|s| !s.trim().is_empty());
        if name.is_none() || !names.insert(name.unwrap()) {
            return Err("benchmark arm names must be nonempty and unique".into());
        }
        if !matches!(
            arm["role"].as_str(),
            Some("reference" | "baseline" | "candidate" | "control")
        ) || !arm["method"].is_object()
            || arm["method"]["id"].as_str().is_none_or(|s| s.is_empty())
        {
            return Err("benchmark arms need a known role and a method object with an id".into());
        }
    }
    if !arms.iter().any(|a| a["role"] == "reference") {
        return Err("benchmark requires a reference arm".into());
    }
    let controls: Vec<_> = arms.iter().filter(|a| a["role"] == "control").collect();
    if controls.is_empty()
        || controls.iter().any(|control| {
            !arms.iter().any(|arm| {
                arm["role"] != "control"
                    && arm["name"] != control["name"]
                    && arm["method"] == control["method"]
            })
        })
    {
        return Err("benchmark requires matching A/A controls, including method parameters".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn original() -> Value {
        serde_json::from_str(include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../../research/pkm_native_rootfinder_e2e_20261127/spec-20261185.json"
        )))
        .unwrap()
    }

    #[test]
    fn original_three_curve_specs_pass_unchanged() {
        let texts = [
            include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/../../../../research/pkm_native_rootfinder_e2e_20261127/spec-20261185.json"
            )),
            include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/../../../../research/pkm_native_rootfinder_e2e_20261127/spec-20261221.json"
            )),
            include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/../../../../research/pkm_native_rootfinder_e2e_20261127/spec-20261276.json"
            )),
        ];
        for text in texts {
            let spec: Value = serde_json::from_str(text).unwrap();
            let before = spec.clone();
            validate_benchmark_spec(&spec).unwrap();
            assert_eq!(spec, before);
        }
    }

    #[test]
    fn old_deployed_fixture_remains_supported() {
        let spec = serde_json::from_str(include_str!("../../l2-validation.json")).unwrap();
        validate_benchmark_spec(&spec).unwrap();
    }

    #[test]
    fn policy_cannot_be_omitted_or_relabelled_as_legacy() {
        let mut spec = original();
        for invalid in [
            Value::Null,
            json!({}),
            json!({"mode":"legacy"}),
            json!({"mode":"unknown"}),
            json!({"mode":"diagnostic","off_panel_reason":"short"}),
            json!({"mode":"smoke","off_panel_reason":"unexpected field"}),
        ] {
            spec["curve_policy"] = invalid;
            assert!(validate_benchmark_spec(&spec).is_err());
        }
        spec = original();
        spec["schema"] = json!("ecbench.spec/v1");
        assert!(validate_benchmark_spec(&spec).is_err());
        spec["schema"] = json!("ecbench.spec/v999");
        assert!(validate_benchmark_spec(&spec).is_err());
    }

    #[test]
    fn phase_shape_is_checked_without_asserting_panel_admission() {
        let mut spec = original();
        spec["curve_policy"] = json!({"mode":"phase","phase":1});
        validate_benchmark_spec(&spec).unwrap();
        for phase in [json!(0), json!(256), json!("1"), json!(1.5)] {
            spec["curve_policy"]["phase"] = phase;
            assert!(validate_benchmark_spec(&spec).is_err());
        }
    }

    #[test]
    fn measurement_and_control_requirements_are_preserved() {
        for (key, value) in [
            ("isolation_required", json!("L0")),
            ("rounds", json!(4)),
            ("rounds", json!("6")),
            ("warmup", json!(0)),
            ("warmup", json!(1.5)),
        ] {
            let mut spec = original();
            spec["measurement"][key] = value;
            assert!(validate_benchmark_spec(&spec).is_err());
        }
        let mut spec = original();
        spec["arms"]
            .as_array_mut()
            .unwrap()
            .retain(|a| a["role"] != "reference");
        assert!(validate_benchmark_spec(&spec).is_err());
        spec = original();
        let control = spec["arms"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|a| a["role"] == "control")
            .unwrap();
        control["method"]["params"]["max_trials"] = json!(999);
        assert!(validate_benchmark_spec(&spec).is_err());
        spec = original();
        let duplicate = spec["arms"][0].clone();
        spec["arms"].as_array_mut().unwrap().push(duplicate);
        assert!(validate_benchmark_spec(&spec).is_err());
    }
}

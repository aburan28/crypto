use conductor120_endpoint_tools::*;
use num_bigint::BigUint;
use serde_json::{json, Value};
use std::{collections::BTreeSet, fs, path::Path};
fn read(p: impl AsRef<Path>) -> Result<Value> {
    Ok(serde_json::from_slice(&fs::read(p)?)?)
}
fn decimal(v: &Value) -> Result<BigUint> {
    let s = v.as_str().ok_or("decimal string")?;
    need(
        !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit()),
        "decimal syntax",
    )?;
    let n = BigUint::parse_bytes(s.as_bytes(), 10).ok_or("integer parse")?;
    need(n.to_string() == s, "canonical decimal")?;
    Ok(n)
}
fn hexpoint(v: &Value) -> Result<Value> {
    let a = v.as_array().ok_or("point array")?;
    need(a.len() == 2, "two coordinates")?;
    Ok(json!([
        format!("0x{:x}", decimal(&a[0])?),
        format!("0x{:x}", decimal(&a[1])?)
    ]))
}
fn compact(v: &Value) -> Result<Value> {
    let a = v.as_array().ok_or("compact array")?;
    need(a.len() == 4, "four compact coordinates")?;
    for v in a {
        decimal(v)?;
    }
    Ok(json!({"kind":"finite","coordinates":a}))
}
fn run() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    need(
        a.len() == 5,
        "encode field-dir old-endpoint-inputs old-fixture.json new-output-dir-with-coordinates",
    )?;
    let field = Path::new(&a[1]);
    let old = Path::new(&a[2]);
    let out = Path::new(&a[4]);
    let c = read(out.join("coordinates.json"))?;
    let mut params = read(field.join("source/native-input.json"))?;
    params["points"] = json!([]);
    exact120(
        params["ell"].as_str().ok_or("ell string")?,
        params["subgroup_order"].as_str().ok_or("q string")?,
    )?;
    let original = read(old.join("cases.json"))?;
    need(
        decimal(&original["ell"])?.bits() == 80 && original["r"] == 2489023279u64,
        "preserved prior80/q32 panel",
    )?;
    need(
        original["scalar_values"] == json!([1, 2, 3, 17, 65537, 1073741823, 2489023278u64])
            && original["scalar_batch_repetitions"] == 64
            && original["warmup_rounds"] == 1
            && original["measured_rounds"] == 6
            && original["IC_factor_base_size"] == 32
            && original["IC_trial_cap"] == 10000,
        "unchanged full workload",
    )?;
    let source = params["source_object_uid"].as_str().ok_or("source UID")?;
    let cover = params["cover_object_uid"].as_str().ok_or("cover UID")?;
    need(
        !source.is_empty() && !cover.is_empty() && source != cover,
        "distinct object UIDs",
    )?;
    let coeff = &params["source"];
    let models = json!([
 {"tag":"source_E","a":coeff[0],"b":coeff[1],"generator":c["source_generator"],"object_uid":source,"arithmetic_object_uid":source},
 {"tag":"compact_C_via_Pi","a":coeff[0],"b":coeff[1],"generator":c["projected_generator"],"compact_generator":compact(&c["compact_generator"] )?,"object_uid":cover,"arithmetic_object_uid":source,"representation":"C coordinates; arithmetic transported by explicit Pi to E"},
 {"tag":"E_projected_generator_control","a":coeff[0],"b":coeff[1],"generator":c["projected_generator"],"object_uid":source,"arithmetic_object_uid":source}]);
    let mut points = Vec::new();
    for (name, is_compact) in [
        ("source_targets", false),
        ("compact_targets", true),
        ("projected_targets", false),
    ] {
        let a = c[name].as_array().ok_or("target array")?;
        need(a.len() == 32, "exact32 target panel")?;
        let p: Vec<Value> = a
            .iter()
            .map(|v| if is_compact { compact(v) } else { hexpoint(v) })
            .collect::<Result<_>>()?;
        need(
            p.iter()
                .map(Value::to_string)
                .collect::<BTreeSet<_>>()
                .len()
                == 32,
            "distinct target encodings",
        )?;
        points.push(p);
    }
    let mut data = json!({"schema":original["schema"],"parameters":params,"p":params["p"],"N":params["source_group_order"],"r":original["r"],"ell":params["ell"],"models":models,"points":points});
    for key in [
        "scalar_values",
        "scalar_batch_repetitions",
        "warmup_rounds",
        "measured_rounds",
        "solver_seed",
        "IC_factor_base_size",
        "IC_trial_cap",
    ] {
        data[key] = original[key].clone();
    }
    let mut fixture = read(&a[3])?;
    need(
        fixture["cases"].as_array().ok_or("cases")?.len() == 65,
        "full65 contexts",
    )?;
    let controls = fixture["cases"].as_array().unwrap()[..64].to_vec();
    let mut ps = vec![json!({"kind":"origin"})];
    ps.extend(points[1].clone());
    fixture["cases"][64] = json!({"parameters":params,"points":ps});
    need(
        fixture["cases"].as_array().unwrap()[..64] == controls,
        "preserve64 legacy contexts",
    )?;
    for (name, v) in [("cases.json", data), ("fixture.json", fixture)] {
        let mut bytes = serde_json::to_vec_pretty(&v)?;
        bytes.push(b'\n');
        create(&out.join(name), &bytes)?;
    }
    for name in ["answers.json", "answers.gpvec"] {
        create(&out.join(name), &fs::read(old.join(name))?)?;
    }
    println!("PASS exact120/q32 binding;32matched targets;64legacy contexts and full solver/scalar workload preserved; no curve arithmetic");
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("ERROR:{e}");
        std::process::exit(2);
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn decimal_radix_conversion_is_exact_and_strict() {
        assert_eq!(
            hexpoint(&json!(["18446744073709551616", "0"])).unwrap(),
            json!(["0x10000000000000000", "0x0"])
        );
        assert!(decimal(&json!("01")).is_err());
        assert!(decimal(&json!("-1")).is_err());
        assert!(compact(&json!(["1", "2"])).is_err());
    }
}

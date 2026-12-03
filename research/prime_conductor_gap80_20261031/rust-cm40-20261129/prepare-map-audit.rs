//! Convert a completed Rust evaluator receipt to the independent PARI dialect.
use serde_json::{json, Value};
use std::{fs, path::PathBuf};
fn numeric(v: &Value) -> Value {
    match v {
        Value::String(s) => serde_json::from_str(s).expect("numeric receipt string"),
        Value::Array(a) => Value::Array(a.iter().map(numeric).collect()),
        _ => v.clone(),
    }
}
fn main() {
    let mut args = std::env::args().skip(1);
    let dir = PathBuf::from(args.next().expect("candidate audit directory"));
    let result = PathBuf::from(args.next().expect("completed main result.json"));
    let cv: Value =
        serde_json::from_slice(&fs::read(dir.join("candidate-audit.gpvec")).unwrap()).unwrap();
    let m: Value = serde_json::from_slice(&fs::read(result).unwrap()).unwrap();
    assert_eq!(m["status"], "complete_evaluation");
    let images = m["images"].as_array().unwrap();
    let v = numeric(&json!([
        m["codomain"],
        images
            .iter()
            .map(|i| i["input"].clone())
            .collect::<Vec<_>>(),
        images
            .iter()
            .map(|i| i["image"].clone())
            .collect::<Vec<_>>(),
        m["kernel_pairs_covered"],
        m["ell"],
        m["p"]
    ]));
    let out = dir.join("main-audit.gpvec");
    assert!(!out.exists(), "refuse existing receipt");
    fs::write(out, serde_json::to_vec(&json!([cv, v])).unwrap()).unwrap();
}

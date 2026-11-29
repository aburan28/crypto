//! Serialize numeric receipts, without claiming to verify their mathematics.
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
    let dir = PathBuf::from(std::env::args().nth(1).expect("fresh output directory"));
    fs::create_dir(&dir).expect("refuse existing output directory");
    let candidate = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("candidate.json");
    let c: Value = serde_json::from_slice(&fs::read(candidate).unwrap()).unwrap();
    let receipt = json!([
        c["p"],
        c["ell"],
        c["r"],
        c["group_order_model"],
        c["auxiliary_group_order_model"],
        c["auxiliary_source"],
        c["source"],
        c["kernel"],
        c["auxiliary_probe_candidates"],
        c["auxiliary_five_torsion"],
        c["generator"],
        c["map_input_scalars"],
        c["map_input_points"]
    ]);
    fs::write(
        dir.join("candidate-audit.gpvec"),
        serde_json::to_vec(&numeric(&receipt)).unwrap(),
    )
    .unwrap();
}

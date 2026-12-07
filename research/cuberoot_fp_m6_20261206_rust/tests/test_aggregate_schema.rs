//! Schema-pinning test for the rust toy-catalog runner's
//! `runs/rust_catalog_toy_uniform_aggregate.json` aggregate output.
//!
//! This is the Rust-native equivalent of
//! `research/cuberoot_fp_m6_20261206/tests/test_aggregate_schema.py`.
//! Compared to that Python version:
//!
//! - the path is relative to this test file (no Python-relative
//!   `..` arithmetics);
//! - serde_json parses the artifact natively;
//! - the contract is owned by the rust port, where the runner lives.
//!
//! Schema contract (v56):
//!
//!   top-level keys (exactly these six):
//!     killed_count         int
//!     kinds                int (the count, see main.rs)
//!     mismatch_count       int
//!     no_decode_count      int
//!     rows                 list of 7 entries
//!     verified_eq_count    int
//!
//!   healthy post-v23-v32 ride:
//!     verified_eq_count == 7
//!     kinds              == 7
//!     mismatch_count     == 0
//!     no_decode_count    == 0
//!
//! A failure here signals that `cargo run --release --bin
//! run_toy_catalog` (the rust toy runner) emitted a structural
//! drift in its aggregate output.  Useful as a regression gate
//! on every PR touching the rust port's runner.

use std::fs;

const AGGREGATE_REL_PATH: &str = "runs/rust_catalog_toy_uniform_aggregate.json";

fn read_aggregate_as_value() -> serde_json::Value {
    let path = format!("{}/{}", env!("CARGO_MANIFEST_DIR"), AGGREGATE_REL_PATH);
    let raw = fs::read_to_string(&path).unwrap_or_else(|e| {
        panic!(
            "rust aggregate missing at {}: {e}; did the rust \
             runner artifact run?",
            path
        )
    });
    serde_json::from_str(&raw)
        .unwrap_or_else(|e| panic!("rust aggregate at {} is not valid JSON: {e}", path))
}

fn read_kinds_count(v: &serde_json::Value) -> u64 {
    let kinds = v.get("kinds").expect("kinds key present");
    match kinds {
        serde_json::Value::Number(n) => n.as_u64().expect("kinds integer must be unsigned"),
        serde_json::Value::Object(o) => o.values().filter_map(|v| v.as_u64()).sum::<u64>(),
        _ => panic!("unexpected kinds shape: {kinds}"),
    }
}

#[test]
fn aggregate_top_level_keys_present() {
    let v = read_aggregate_as_value();
    let obj = v.as_object().expect("aggregate is JSON object");
    let expected_keys = [
        "killed_count",
        "kinds",
        "mismatch_count",
        "no_decode_count",
        "rows",
        "verified_eq_count",
    ];
    let mut actual_keys: Vec<&str> = obj.keys().map(|k| k.as_str()).collect();
    actual_keys.sort();
    let mut expected_keys_vec: Vec<&str> = expected_keys.to_vec();
    expected_keys_vec.sort();
    assert_eq!(
        actual_keys, expected_keys_vec,
        "rust aggregate top-level keys drifted"
    );
}

#[test]
fn aggregate_has_seven_rows() {
    let v = read_aggregate_as_value();
    let rows = v
        .get("rows")
        .and_then(|x| x.as_array())
        .expect("rows is JSON array");
    assert_eq!(
        rows.len(),
        7,
        "rust aggregate must have 7 rows; got {}",
        rows.len()
    );
}

#[test]
fn aggregate_verified_eq_count_equals_seven() {
    let v = read_aggregate_as_value();
    let n = v
        .get("verified_eq_count")
        .and_then(|x| x.as_u64())
        .expect("verified_eq_count is unsigned integer");
    assert_eq!(n, 7, "verified_eq_count regressed: got {n}, expected 7");
}

#[test]
fn aggregate_kinds_count_equals_seven() {
    let v = read_aggregate_as_value();
    let n = read_kinds_count(&v);
    assert_eq!(n, 7, "rust aggregate `kinds` count: got {n}, expected 7");
}

#[test]
fn aggregate_zero_mismatch_or_nodecode() {
    let v = read_aggregate_as_value();
    let m = v
        .get("mismatch_count")
        .and_then(|x| x.as_u64())
        .expect("mismatch_count is unsigned integer");
    let nd = v
        .get("no_decode_count")
        .and_then(|x| x.as_u64())
        .expect("no_decode_count is unsigned integer");
    assert_eq!(
        m, 0,
        "MISMATCH count is non-zero ({m}) -- catalog row regressed"
    );
    assert_eq!(
        nd, 0,
        "no_decode count is non-zero ({nd}) -- anchored-solve regressed"
    );
}

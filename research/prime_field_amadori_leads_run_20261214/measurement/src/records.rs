//! Loading and extraction helpers for the run's raw records.
//!
//! Every accessor fails loudly when a field is missing: the replay must not
//! silently skip a case, because coverage is the whole point.

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use serde_json::Value;
use sha2::{Digest, Sha256};

pub fn read_json(path: &Path) -> Value {
    let s = fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("read {}: {e}", path.display()));
    serde_json::from_str(&s)
        .unwrap_or_else(|e| panic!("parse {}: {e}", path.display()))
}

pub fn sha256_file(path: &Path) -> String {
    let bytes = fs::read(path).unwrap_or_else(|e| panic!("read {}: {e}", path.display()));
    let d = Sha256::digest(&bytes);
    d.iter().map(|b| format!("{b:02x}")).collect()
}

pub fn sha256_bytes(bytes: &[u8]) -> String {
    let d = Sha256::digest(bytes);
    d.iter().map(|b| format!("{b:02x}")).collect()
}

/// Extract a u64 from a JSON number (or a JSON string that parses as one).
pub fn u64_at(v: &Value, key: &str) -> u64 {
    match v.get(key) {
        Some(Value::Number(n)) => n.as_u64().unwrap_or_else(|| {
            panic!("{key}: number out of u64 range: {n}")
        }),
        Some(Value::String(s)) => s
            .parse::<u64>()
            .unwrap_or_else(|_| panic!("{key}: string not a u64: {s:?}")),
        other => panic!("{key}: missing or not a number: {other:?}"),
    }
}

pub fn f64_at(v: &Value, key: &str) -> f64 {
    v.get(key)
        .and_then(|n| n.as_f64())
        .unwrap_or_else(|| panic!("{key}: missing or not a number"))
}

pub fn bool_at(v: &Value, key: &str) -> bool {
    v.get(key)
        .and_then(|b| b.as_bool())
        .unwrap_or_else(|| panic!("{key}: missing or not a bool"))
}

pub fn str_at<'a>(v: &'a Value, key: &str) -> &'a str {
    v.get(key)
        .and_then(|s| s.as_str())
        .unwrap_or_else(|| panic!("{key}: missing or not a string"))
}

pub fn opt_str_at(v: &Value, key: &str) -> Option<String> {
    match v.get(key) {
        Some(Value::String(s)) => Some(s.clone()),
        Some(Value::Null) | None => None,
        other => panic!("{key}: unexpected type: {other:?}"),
    }
}

pub fn arr_at<'a>(v: &'a Value, key: &str) -> &'a Vec<Value> {
    v.get(key)
        .and_then(|a| a.as_array())
        .unwrap_or_else(|| panic!("{key}: missing or not an array"))
}

pub fn obj_at<'a>(v: &'a Value, key: &str) -> &'a Value {
    v.get(key)
        .unwrap_or_else(|| panic!("{key}: missing"))
}

/// A `(x, y)` pair stored as `[x, y]`.
pub fn xy(v: &Value) -> (u64, u64) {
    let a = v.as_array().unwrap_or_else(|| panic!("expected [x, y] array"));
    assert_eq!(a.len(), 2, "expected [x, y] pair");
    (
        a[0].as_u64().unwrap_or_else(|| panic!("x not a u64")),
        a[1].as_u64().unwrap_or_else(|| panic!("y not a u64")),
    )
}

/// A labeled base point `[x, y, u, v]` as in the L2/L3/L4 `parts` records.
pub fn labeled_point(v: &Value) -> (u64, u64, u64, u64) {
    let a = v.as_array().unwrap_or_else(|| panic!("expected [x, y, u, v] array"));
    assert_eq!(a.len(), 4, "expected [x, y, u, v] quadruple");
    (
        a[0].as_u64().unwrap_or_else(|| panic!("x not a u64")),
        a[1].as_u64().unwrap_or_else(|| panic!("y not a u64")),
        a[2].as_u64().unwrap_or_else(|| panic!("u not a u64")),
        a[3].as_u64().unwrap_or_else(|| panic!("v not a u64")),
    )
}

/// A `(u, v)` label pair `[[u1, v1], [u2, v2], ...]`.
pub fn labels(v: &Value) -> Vec<(u64, u64)> {
    v.as_array()
        .unwrap_or_else(|| panic!("expected label array"))
        .iter()
        .map(|p| {
            let a = p.as_array().unwrap_or_else(|| panic!("expected [u, v]"));
            assert_eq!(a.len(), 2);
            (
                a[0].as_u64().unwrap_or_else(|| panic!("u not a u64")),
                a[1].as_u64().unwrap_or_else(|| panic!("v not a u64")),
            )
        })
        .collect()
}

pub fn signs(v: &Value) -> Vec<i64> {
    v.as_array()
        .unwrap_or_else(|| panic!("expected sign array, got: {v}"))
        .iter()
        .map(|s| {
            let n = s.as_i64().unwrap_or_else(|| panic!("sign not an integer"));
            assert!(n == 1 || n == -1, "sign not +/-1: {n}");
            n
        })
        .collect()
}

/// Fixture parameters as recorded in `fixture_checks`.
#[derive(Clone, Debug)]
pub struct FixtureParams {
    pub id: String,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub gx: u64,
    pub gy: u64,
    pub q: Option<(u64, u64)>,
    pub hasse: (u64, u64),
}

pub fn fixture_params(fc: &Value) -> FixtureParams {
    let id = str_at(fc, "fixture").to_string();
    let p = u64_at(fc, "p");
    let a = u64_at(fc, "a");
    let b = u64_at(fc, "b");
    let r = u64_at(fc, "r");
    let g = xy(obj_at(fc, "G"));
    let q = match fc.get("Q_public") {
        Some(v) if !v.is_null() => Some(xy(v)),
        _ => None,
    };
    let hasse = xy(obj_at(fc, "hasse_interval"));
    FixtureParams { id, p, a, b, r, gx: g.0, gy: g.1, q, hasse }
}

/// Parse a `SHA256SUMS`-style sidecar: lines of `<hex>  <relative/path>`.
pub fn parse_sha256sums(text: &str) -> BTreeMap<String, String> {
    let mut out = BTreeMap::new();
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        let mut parts = line.splitn(2, ' ');
        let hex = parts.next().unwrap_or("");
        let rest = parts.next().unwrap_or("");
        let path = rest.trim_start_matches(|c| c == ' ').to_string();
        out.insert(path, hex.to_string());
    }
    out
}
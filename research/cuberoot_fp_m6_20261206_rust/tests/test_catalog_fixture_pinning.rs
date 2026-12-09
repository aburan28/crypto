//! Catalog-fixture contract test (rust-native).
//!
//! Mirrors `tests/test_catalog_fixture.py` (v46) and
//! `tests/test_catalog_convention.py` (v49).  Where those test the
//! fixture contract from python's read, this file pins the same
//! contract from rust's read.
//!
//! Pins:
//! - exactly 7 rows
//! - p-values exactly {13, 19, 29, 37, 41, 47, 53}
//! - toy-scale:  p <= 53
//! - canonical fields present (lmfdb_label, p, a, b, r)
//! - r > 0
//! - lmfdb_label uniqueness
//! - a, b in F_p

use std::collections::BTreeSet;
use std::fs;

const CATALOG_REL_PATH: &str = "cuberoot_fp_m6_20261206/runs/lmfdb_verified_toy_curves.json";

#[derive(serde::Deserialize)]
struct Curve {
    lmfdb_label: String,
    p: u64,
    a: u64,
    b: u64,
    r: u64,
}

#[derive(serde::Deserialize)]
struct Catalog {
    verified_curves: Vec<Curve>,
}

fn load_catalog() -> Catalog {
    // CARGO_MANIFEST_DIR is cuberoot_fp_m6_20261206_rust/.
    // The catalog fixture lives at the sibling lane
    // `cuberoot_fp_m6_20261206/runs/...`.
    let path = format!("{}/../{}", env!("CARGO_MANIFEST_DIR"), CATALOG_REL_PATH,);
    let raw = fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("catalog fixture missing at {path}: {e}"));
    serde_json::from_str(&raw)
        .unwrap_or_else(|e| panic!("catalog fixture at {path} is not valid JSON: {e}"))
}

#[test]
fn catalog_has_seven_rows() {
    let cat = load_catalog();
    assert_eq!(
        cat.verified_curves.len(),
        7,
        "catalog must have 7 verified rows; got {}",
        cat.verified_curves.len()
    );
}

#[test]
fn catalog_p_values_match_expected_set() {
    let cat = load_catalog();
    let expected: BTreeSet<u64> = [13u64, 19, 29, 37, 41, 47, 53].into_iter().collect();
    let actual: BTreeSet<u64> = cat.verified_curves.iter().map(|c| c.p).collect();
    assert_eq!(
        actual, expected,
        "catalog p values drifted from expected set"
    );
}

#[test]
fn catalog_p_toy_scale_at_most_53() {
    let cat = load_catalog();
    for c in &cat.verified_curves {
        assert!(c.p <= 53, "toy-scale violated: p={} > 53", c.p);
    }
}

#[test]
fn catalog_required_keys_present() {
    let cat = load_catalog();
    // serde::Deserialize would have already failed if any were
    // missing; this test exists as a structural pin in case
    // someone relaxes the deserialize.
    for c in &cat.verified_curves {
        assert!(!c.lmfdb_label.is_empty(), "row with empty lmfdb_label");
    }
}

#[test]
fn catalog_order_positive() {
    let cat = load_catalog();
    for c in &cat.verified_curves {
        assert!(c.r > 0, "row {}: r={} not > 0", c.lmfdb_label, c.r);
    }
}

#[test]
fn catalog_labels_unique() {
    let cat = load_catalog();
    let labels: BTreeSet<&str> = cat
        .verified_curves
        .iter()
        .map(|c| c.lmfdb_label.as_str())
        .collect();
    assert_eq!(
        labels.len(),
        cat.verified_curves.len(),
        "non-unique lmfdb_labels in catalog"
    );
}

#[test]
fn catalog_a_b_in_f_p() {
    let cat = load_catalog();
    for c in &cat.verified_curves {
        assert!(
            c.a < c.p,
            "row {} a={} not in F_p (p={})",
            c.lmfdb_label,
            c.a,
            c.p
        );
        assert!(
            c.b < c.p,
            "row {} b={} not in F_p (p={})",
            c.lmfdb_label,
            c.b,
            c.p
        );
    }
}

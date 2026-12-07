//! Catalog-convention test (rust-native).
//!
//! Mirrors `tests/test_catalog_convention.py` (v49, Python).
//!
//! Pins:
//! - catalog's `r` matches `count_curve_order_simple(p, a, b)`
//!   computed independently on each row
//! - Hasse-theorem bound: `|r - (p+1)| <= 2*sqrt(p)` for `p < 60`
//!
//! Requires `count_curve_order_simple` to exist in `cuberoot_fp_m6`.
//! Post-v60 the function exists in `lib.rs` (mirrors `src/curve.py`).

use std::collections::BTreeSet;
use std::fs;

use cuberoot_fp_m6::count_curve_order_simple;

const CATALOG_REL_PATH: &str = "cuberoot_fp_m6_20261206/runs/lmfdb_verified_toy_curves.json";

#[derive(serde::Deserialize)]
#[allow(dead_code)]
struct Curve {
    lmfdb_label: String,
    p: u64,
    a: u64,
    b: u64,
    r: u64,
}

#[derive(serde::Deserialize)]
#[allow(dead_code)]
struct Catalog {
    verified_curves: Vec<Curve>,
}

fn load_catalog() -> Catalog {
    let path = format!("{}/../{}", env!("CARGO_MANIFEST_DIR"), CATALOG_REL_PATH,);
    let raw = fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("catalog fixture missing at {path}: {e}"));
    serde_json::from_str(&raw)
        .unwrap_or_else(|e| panic!("catalog fixture at {path} is not valid JSON: {e}"))
}

#[test]
fn catalog_r_matches_count_order_simple() {
    let cat = load_catalog();
    for c in &cat.verified_curves {
        let computed = count_curve_order_simple(c.p, c.a, c.b)
            .unwrap_or_else(|| panic!("count failed for {}", c.lmfdb_label));
        assert_eq!(
            computed, c.r,
            "row {}: count_curve_order_simple(p={}, a={}, b={}) = \
             {}; catalog said r={}",
            c.lmfdb_label, c.p, c.a, c.b, computed, c.r
        );
    }
}

#[test]
fn catalog_r_is_in_hasse_interval_for_p_lt_60() {
    // Hasse's theorem:  |r - (p+1)| <= 2*sqrt(p).
    let cat = load_catalog();
    for c in &cat.verified_curves {
        let p = c.p;
        if p >= 60 {
            continue;
        }
        let diff = (c.r as i128 - (p as i128 + 1)).unsigned_abs();
        let bound = (2 * (p as f64).sqrt() as u128) + 1;
        assert!(
            diff <= bound,
            "row {}: |r - (p+1)| = {} > bound {} for p={}",
            c.lmfdb_label,
            diff,
            bound,
            p
        );
    }
}

#[test]
fn catalogue_p_values_consistent_with_inventory_helper() {
    // Sanity:  the catalog's p values are processed by the
    // curve-inventory helper without panicking.
    let cat = load_catalog();
    let p_set: BTreeSet<u64> = cat.verified_curves.iter().map(|c| c.p).collect();
    for &p in &p_set {
        let _ = count_curve_order_simple(p, 0, 2).expect("count must succeed for toy-scale p");
    }
}

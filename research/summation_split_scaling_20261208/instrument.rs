//! Make counter-only copies of the baseline and production source modules.
use std::{env, fs, path::Path};
fn replace_one(s: &mut String, old: &str, new: &str) {
    assert_eq!(
        s.matches(old).count(),
        1,
        "unexpected source pattern: {old}"
    );
    *s = s.replacen(old, new, 1);
}
fn instrument(path: &str, output: &Path, candidate: bool) {
    let mut s = fs::read_to_string(path).unwrap();
    // `include!` needs the module documentation removed; no code is changed.
    while s.starts_with("//!") {
        let end = s.find('\n').expect("module documentation line");
        s.drain(..=end);
    }
    let statics = r#"use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};
pub static MULS: AtomicU64=AtomicU64::new(0);
pub static ADDS: AtomicU64=AtomicU64::new(0);
pub static REMS: AtomicU64=AtomicU64::new(0);
pub static GRID_MULS: AtomicU64=AtomicU64::new(0);
pub static GRID_ADDS: AtomicU64=AtomicU64::new(0);
pub static GRID_REMS: AtomicU64=AtomicU64::new(0);
pub static UPDATES: AtomicU64=AtomicU64::new(0);
pub static SKIPS: AtomicU64=AtomicU64::new(0);
fn reset_counts() { for c in [&MULS,&ADDS,&REMS,&GRID_MULS,&GRID_ADDS,&GRID_REMS,&UPDATES,&SKIPS] {c.store(0,AtomicOrdering::Relaxed);} }
"#;
    let mul_anchor = "fn mul(a: u64, b: u64, p: u64) -> u64 {";
    replace_one(&mut s, mul_anchor, &format!("{statics}\n{mul_anchor}\n    MULS.fetch_add(1,AtomicOrdering::Relaxed); REMS.fetch_add(1,AtomicOrdering::Relaxed);"));
    replace_one(
        &mut s,
        "    let n = domains.len();",
        "    reset_counts();\n    let n = domains.len();",
    );
    let update = "tensor[index] = (tensor[index] + coefficient) % p;";
    replace_one(&mut s, update, &format!("ADDS.fetch_add(1,AtomicOrdering::Relaxed); REMS.fetch_add(1,AtomicOrdering::Relaxed); {update}"));
    let batch = "transformed[target_start + suffix] += tensor[source] * x_power;";
    replace_one(&mut s, batch, &format!("MULS.fetch_add(1,AtomicOrdering::Relaxed); ADDS.fetch_add(1,AtomicOrdering::Relaxed); {batch}"));
    replace_one(
        &mut s,
        "*value %= p;",
        "REMS.fetch_add(1,AtomicOrdering::Relaxed); *value %= p;",
    );
    let unbatched = "(transformed[target] + tensor[source] * x_power) % p;";
    replace_one(&mut s, unbatched, "{ MULS.fetch_add(1,AtomicOrdering::Relaxed); ADDS.fetch_add(1,AtomicOrdering::Relaxed); REMS.fetch_add(1,AtomicOrdering::Relaxed); (transformed[target] + tensor[source] * x_power) % p };");
    if candidate {
        let coeff = "coefficients[k] = (coefficients[k] + mul(coefficient, xy, p)) % p;";
        replace_one(&mut s, coeff, &format!("ADDS.fetch_add(1,AtomicOrdering::Relaxed); REMS.fetch_add(1,AtomicOrdering::Relaxed); {coeff}"));
        let horner = "v = (mul(v, domains[0][k], p) + coefficients[exponent]) % p;";
        replace_one(&mut s, horner, &format!("ADDS.fetch_add(1,AtomicOrdering::Relaxed); REMS.fetch_add(1,AtomicOrdering::Relaxed); {horner}"));
        let skip = "if factor == 0 {\n                continue;\n            }";
        replace_one(
            &mut s,
            skip,
            "if factor == 0 { SKIPS.fetch_add(1,AtomicOrdering::Relaxed); continue; }",
        );
    }
    let snapshot = "    let mut points = Vec::new();";
    replace_one(&mut s, snapshot, &format!("    GRID_MULS.store(MULS.load(AtomicOrdering::Relaxed),AtomicOrdering::Relaxed); GRID_ADDS.store(ADDS.load(AtomicOrdering::Relaxed),AtomicOrdering::Relaxed); GRID_REMS.store(REMS.load(AtomicOrdering::Relaxed),AtomicOrdering::Relaxed);\n{snapshot}"));
    let row_loop = "            for j in col..cols {\n                rows[row][j] = sub(rows[row][j], mul(factor, rows[col][j], p), p);";
    replace_one(
        &mut s,
        row_loop,
        &format!(
            "            UPDATES.fetch_add((cols-col) as u64,AtomicOrdering::Relaxed);\n{row_loop}"
        ),
    );
    fs::write(output, s).unwrap();
}
fn main() {
    let out = env::args().nth(1).expect("output directory");
    fs::create_dir(&out).expect("new output directory");
    instrument(
        "research/summation_split_scaling_20261208/baseline.rs",
        &Path::new(&out).join("baseline.rs"),
        false,
    );
    instrument(
        "src/cryptanalysis/f4_fp/split_domain_scaled/mod.rs",
        &Path::new(&out).join("candidate.rs"),
        true,
    );
}

//! Supplementary audit of frozen E40 p8191/B32 m8 census metadata.
//! This does not replace or modify the original scientific qualifier.

use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;

const P: u64 = 8191;
const B: u64 = 32;
const N: u64 = 8024;
const R: u64 = 59;
const H: u64 = N / R;
// Frozen producer's Four has four two-byte labels and Option<Point> with
// two u64 coordinates; its recorded x86_64 Rust layout is 32 bytes.
// This checks the receipt's integer identity, not measured allocator use.
const RECORDED_FOUR_BYTES: u64 = 32;

fn check(ok: bool, message: &str) -> Result<(), String> {
    if ok {
        Ok(())
    } else {
        Err(message.into())
    }
}
fn number(v: &Value, key: &str) -> Result<u64, String> {
    v[key]
        .as_u64()
        .ok_or_else(|| format!("{key}: nonnegative integer required"))
}
fn equal_number(v: &Value, key: &str, expected: u64) -> Result<(), String> {
    check(number(v, key)? == expected, &format!("{key} mismatch"))
}
fn mul(a: u64, b: u64, p: u64) -> u64 {
    (a * b) % p
}
fn sub(a: u64, b: u64, p: u64) -> u64 {
    (a + p - b) % p
}
fn pow(mut a: u64, mut n: u64, p: u64) -> u64 {
    let mut out = 1;
    while n > 0 {
        if n & 1 == 1 {
            out = mul(out, a, p);
        }
        a = mul(a, a, p);
        n >>= 1;
    }
    out
}
fn curve(x: u64) -> u64 {
    (mul(mul(x, x, P), x, P) + P - mul(3, x, P) + 40) % P
}
fn canonical_sqrt(a: u64) -> Option<u64> {
    if a == 0 {
        return Some(0);
    }
    if pow(a, (P - 1) / 2, P) != 1 {
        return None;
    }
    let y = pow(a, (P + 1) / 4, P);
    (mul(y, y, P) == a).then_some(y.min(P - y))
}
fn dickson_32(mut x: u64) -> u64 {
    for _ in 0..5 {
        x = sub(mul(x, x, P), 2, P);
    }
    x
}
fn roots_and_base() -> (Vec<u64>, Vec<(u64, u64)>) {
    let mut roots = Vec::new();
    let mut base = Vec::new();
    for x in 0..P {
        if dickson_32(x) == 0 {
            roots.push(x);
            if let Some(y) = canonical_sqrt(curve(x)) {
                base.push((x, y));
            }
        }
    }
    (roots, base)
}
fn parse_base(v: &Value) -> Result<Vec<(u64, u64)>, String> {
    let data = v["base"].as_array().ok_or("base array missing")?;
    data.iter()
        .map(|p| {
            let x = number(p, "x")?;
            let y = number(p, "y")?;
            Ok((x, y))
        })
        .collect()
}
fn four_entries(base: &[(u64, u64)]) -> u64 {
    let mut total = 0;
    for i in 0..base.len() {
        for j in i + 1..base.len() {
            for k in j + 1..base.len() {
                for m in k + 1..base.len() {
                    total += [i, j, k, m]
                        .iter()
                        .map(|&index| if base[index].1 == 0 { 1 } else { 2 })
                        .product::<u64>();
                }
            }
        }
    }
    total
}
fn parse_labels(row: &Value, base: &[(u64, u64)]) -> Result<Vec<(usize, i8)>, String> {
    let entries = row["labels"].as_array().ok_or("row labels missing")?;
    check(entries.len() == 8, "row label count differs from eight")?;
    let mut labels = Vec::new();
    for item in entries {
        let pair = item.as_array().ok_or("label pair missing")?;
        check(pair.len() == 2, "label pair length")?;
        let index = pair[0].as_u64().ok_or("label index missing")? as usize;
        let sign = pair[1].as_i64().ok_or("label sign missing")?;
        check(
            index < base.len() && (sign == 1 || sign == -1),
            "label out of range",
        )?;
        check(
            base[index].1 != 0 || sign == 1,
            "duplicate zero-ordinate sign",
        )?;
        labels.push((index, sign as i8));
    }
    check(
        labels.windows(2).all(|pair| pair[0].0 < pair[1].0),
        "row columns not strictly sorted",
    )?;
    Ok(labels)
}
fn rank(rows: &[Vec<(usize, i8)>], width: usize) -> usize {
    let mut matrix = rows
        .iter()
        .map(|labels| {
            let mut row = vec![0; width];
            for &(i, sign) in labels {
                row[i] = if sign == 1 { 1 } else { R - 1 };
            }
            row
        })
        .collect::<Vec<Vec<u64>>>();
    let mut lead = 0;
    for col in 0..width {
        let Some(pivot) = (lead..matrix.len()).find(|&i| matrix[i][col] != 0) else {
            continue;
        };
        matrix.swap(lead, pivot);
        let inverse = pow(matrix[lead][col], R - 2, R);
        for v in matrix[lead].iter_mut().skip(col) {
            *v = mul(*v, inverse, R);
        }
        for i in lead + 1..matrix.len() {
            let factor = matrix[i][col];
            if factor != 0 {
                for j in col..width {
                    matrix[i][j] = sub(matrix[i][j], mul(factor, matrix[lead][j], R), R);
                }
            }
        }
        lead += 1;
        if lead == matrix.len() {
            break;
        }
    }
    lead
}
#[derive(Debug)]
struct RowStats {
    count: u64,
    rank: u64,
    covered: u64,
    u_distinct: u64,
    u_max_bin: u64,
}
fn audit_rows(v: &Value, base: &[(u64, u64)]) -> Result<RowStats, String> {
    let raw = v["rows"].as_array().ok_or("rows array missing")?;
    let mut rows = Vec::new();
    let mut unique = BTreeSet::new();
    let mut covered = BTreeSet::new();
    let mut histogram = BTreeMap::<String, u64>::new();
    for row in raw {
        let labels = parse_labels(row, base)?;
        check(unique.insert(labels.clone()), "duplicate row")?;
        for &(i, _) in &labels {
            covered.insert(i);
        }
        let a = row["section"]["a"].as_array().ok_or("section a missing")?;
        let b = row["section"]["b"].as_array().ok_or("section b missing")?;
        check(a.len() == 5 && b.len() == 4, "section shape mismatch")?;
        for coeff in a.iter().chain(b) {
            check(
                coeff.as_u64().is_some_and(|x| x < P),
                "section coefficient not in field",
            )?;
        }
        check(b[3] == 1, "section not normalized")?;
        let u = b[2].as_u64().ok_or("section u absent")?;
        *histogram.entry(u.to_string()).or_default() += 1;
        rows.push(labels);
    }
    let count = raw.len() as u64;
    let actual_rank = rank(&rows, base.len()) as u64;
    let actual_covered = covered.len() as u64;
    let distinct = histogram.len() as u64;
    let max_bin = histogram.values().copied().max().unwrap_or(0);
    check(
        histogram.values().sum::<u64>() == count,
        "histogram count mismatch",
    )?;
    check(v["u_histogram"] == json!(histogram), "u_histogram mismatch")?;
    equal_number(v, "u_distinct", distinct)?;
    equal_number(v, "u_max_bin", max_bin)?;
    equal_number(v, "unique_rows", count)?;
    equal_number(v, "rank", actual_rank)?;
    equal_number(v, "covered_columns", actual_covered)?;
    equal_number(v, "partition_multiplicity", 70)?;
    equal_number(v, "disjoint_matches", 70 * count)?;
    check(
        number(v, "raw_matches")?
            == number(v, "overlap_rejections")? + number(v, "disjoint_matches")?,
        "raw match partition mismatch",
    )?;
    Ok(RowStats {
        count,
        rank: actual_rank,
        covered: actual_covered,
        u_distinct: distinct,
        u_max_bin: max_bin,
    })
}
fn audit(v: &Value) -> Result<(RowStats, u64), String> {
    check(
        v["schema"] == "m61-dickson-m8-census/v1" && v["status"] == "complete",
        "complete census receipt required",
    )?;
    for (key, expected) in [
        ("p", P),
        ("b", B),
        ("curve_order", N),
        ("subgroup_prime", R),
        ("cofactor", H),
    ] {
        equal_number(v, key, expected)?;
    }
    let (roots, base) = roots_and_base();
    check(roots.len() == B as usize, "direct D32 root count mismatch")?;
    check(v["roots"] == json!(roots), "direct D32 roots mismatch")?;
    check(parse_base(v)? == base, "rational base lift mismatch")?;
    let entries = four_entries(&base);
    equal_number(v, "four_table_entries", entries)?;
    equal_number(v, "complement_lookups", entries)?;
    equal_number(v, "four_table_payload_bytes", entries * RECORDED_FOUR_BYTES)?;
    let stats = audit_rows(v, &base)?;
    Ok((stats, entries))
}
fn sha256(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}
fn source_sha256() -> Result<String, String> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut hasher = Sha256::new();
    for (i, path) in ["src/main.rs", "Cargo.toml", "Cargo.lock"]
        .iter()
        .enumerate()
    {
        if i > 0 {
            hasher.update([0]);
        }
        hasher.update(fs::read(root.join(path)).map_err(|e| format!("source {path}: {e}"))?);
    }
    Ok(format!("{:x}", hasher.finalize()))
}
fn audit_file(path: &Path) -> Result<Value, String> {
    let bytes = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let value: Value = serde_json::from_slice(&bytes).map_err(|e| format!("receipt JSON: {e}"))?;
    let (s, entries) = audit(&value)?;
    Ok(
        json!({"schema":"m61-dickson-m8-postrun-audit/v1","passed":true,
        "scope":"supplemental_metadata",
        "source_sha256":source_sha256()?,"receipt_sha256":sha256(&bytes),
        "p":P,"b":B,"roots":B,"base_columns":value["base"].as_array().unwrap().len(),
        "four_table_entries":entries,"recorded_four_bytes":RECORDED_FOUR_BYTES,
        "four_table_payload_bytes":entries*RECORDED_FOUR_BYTES,
        "unique_rows":s.count,"rank":s.rank,"covered_columns":s.covered,
        "partition_multiplicity":70,"u_distinct":s.u_distinct,"u_max_bin":s.u_max_bin}),
    )
}
fn main() {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let result = match args.as_slice() {
        [command, path] if command == "audit" => audit_file(Path::new(path)),
        _ => Err("usage: m61-dickson-m8-postrun-audit audit CENSUS_JSON".into()),
    };
    match result {
        Ok(value) => println!("{value}"),
        Err(error) => {
            eprintln!("POSTRUN_AUDIT_REJECT {error}");
            std::process::exit(1);
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> (Value, Vec<(u64, u64)>) {
        let base = vec![(0, 1); 8];
        let labels = (0..8).map(|i| json!([i, 1])).collect::<Vec<_>>();
        (
            json!({"rows":[{"labels":labels,"section":{"a":[0,0,0,0,0],
            "b":[0,0,5,1]}}],"u_histogram":{"5":1},"u_distinct":1,
            "u_max_bin":1,"unique_rows":1,"rank":1,"covered_columns":8,
            "partition_multiplicity":70,"disjoint_matches":70,
            "raw_matches":70,"overlap_rejections":0}),
            base,
        )
    }
    #[test]
    fn derived_claim_mutations_are_refused() {
        let (good, base) = fixture();
        assert!(audit_rows(&good, &base).is_ok());
        for key in [
            "u_distinct",
            "u_max_bin",
            "rank",
            "covered_columns",
            "partition_multiplicity",
            "disjoint_matches",
        ] {
            let mut bad = good.clone();
            bad[key] = json!(bad[key].as_u64().unwrap() + 1);
            assert!(
                audit_rows(&bad, &base).is_err(),
                "accepted mutation of {key}"
            );
        }
        let mut bad = good.clone();
        bad["u_histogram"]["5"] = json!(2);
        assert!(audit_rows(&bad, &base).is_err());
    }
    #[test]
    fn direct_dickson_root_count() {
        let (roots, base) = roots_and_base();
        assert_eq!(roots.len(), 32);
        assert_eq!(base.len(), 18);
        assert_eq!(four_entries(&base), 48_960);
    }
}

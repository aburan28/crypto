//! Independent exact replay of the fixed Dickson-filter saturation sweep.
//! The certified m8 census is pinned by its original uncompressed SHA-256.
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs::{self, OpenOptions};
use std::io::Write;

const P: u64 = 8191;
const N: u64 = 8024;
const R: u64 = 59;
const K_VALUES: [u64; 6] = [64, 128, 256, 512, 1024, 2048];
const CENSUS_SHA256: &str = "8aaa84d1abc6d8082348c9a62902377468d95e01661f1e0560af022b3d214cd1";

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Point {
    x: u64,
    y: u64,
}
type Maybe = Option<Point>;
#[derive(Clone)]
struct TruthRow {
    labels: Vec<(usize, i8)>,
    u: u64,
    four_sums: Vec<Maybe>,
}

fn err<T>(message: impl Into<String>) -> Result<T, String> {
    Err(message.into())
}
fn check(condition: bool, message: impl Into<String>) -> Result<(), String> {
    if condition {
        Ok(())
    } else {
        err(message)
    }
}
fn hash(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}
fn num(v: &Value, name: &str) -> Result<u64, String> {
    v.get(name)
        .and_then(Value::as_u64)
        .ok_or_else(|| format!("missing u64 {name}"))
}
fn arr<'a>(v: &'a Value, name: &str) -> Result<&'a Vec<Value>, String> {
    v.get(name)
        .and_then(Value::as_array)
        .ok_or_else(|| format!("missing array {name}"))
}
fn equal_num(v: &Value, name: &str, expected: u64) -> Result<(), String> {
    let actual = num(v, name)?;
    check(
        actual == expected,
        format!("{name}: got {actual}, expected {expected}"),
    )
}
fn equal_float(v: &Value, name: &str, expected: f64) -> Result<(), String> {
    let actual = v
        .get(name)
        .and_then(Value::as_f64)
        .ok_or_else(|| format!("missing f64 {name}"))?;
    check(
        actual.to_bits() == expected.to_bits(),
        format!("{name}: got {actual}, expected {expected}"),
    )
}
fn add_f(a: u64, b: u64) -> u64 {
    (a + b) % P
}
fn sub_f(a: u64, b: u64) -> u64 {
    (a + P - b) % P
}
fn mul_f(a: u64, b: u64) -> u64 {
    a * b % P
}
fn pow_f(mut a: u64, mut e: u64) -> u64 {
    let mut z = 1;
    while e > 0 {
        if e & 1 != 0 {
            z = mul_f(z, a);
        }
        e >>= 1;
        if e > 0 {
            a = mul_f(a, a);
        }
    }
    z
}
fn rhs(x: u64) -> u64 {
    add_f(sub_f(mul_f(mul_f(x, x), x), mul_f(3, x)), 40)
}
fn on_curve(q: Point) -> bool {
    q.x < P && q.y < P && mul_f(q.y, q.y) == rhs(q.x)
}
fn sqrt(a: u64) -> Option<u64> {
    let y = pow_f(a, (P + 1) / 4);
    if mul_f(y, y) == a {
        Some(y)
    } else {
        None
    }
}
fn minus(p: Maybe) -> Maybe {
    p.map(|q| Point {
        x: q.x,
        y: sub_f(0, q.y),
    })
}
fn plus(a: Maybe, b: Maybe) -> Maybe {
    let (Some(a), Some(b)) = (a, b) else {
        return a.or(b);
    };
    if a.x == b.x && add_f(a.y, b.y) == 0 {
        return None;
    }
    let slope = if a.x == b.x {
        mul_f(
            sub_f(mul_f(3, mul_f(a.x, a.x)), 3),
            pow_f(mul_f(2, a.y), P - 2),
        )
    } else {
        mul_f(sub_f(b.y, a.y), pow_f(sub_f(b.x, a.x), P - 2))
    };
    let x = sub_f(sub_f(mul_f(slope, slope), a.x), b.x);
    let y = sub_f(mul_f(slope, sub_f(a.x, x)), a.y);
    Some(Point { x, y })
}
fn dickson(mut x: u64, k: u64) -> u64 {
    for _ in 0..k.trailing_zeros() {
        x = sub_f(mul_f(x, x), 2);
    }
    x
}
fn selected(q: Maybe, k: u64) -> bool {
    q.is_some_and(|v| dickson(v.x, k) == 0)
}
fn point(v: &Value) -> Result<Point, String> {
    let q = Point {
        x: num(v, "x")?,
        y: num(v, "y")?,
    };
    check(on_curve(q), "point not on registered curve")?;
    Ok(q)
}
fn labels(v: &Value) -> Result<Vec<(usize, i8)>, String> {
    let a = v.as_array().ok_or("row labels not array")?;
    check(a.len() == 8, "row needs eight signed labels")?;
    let mut out = Vec::with_capacity(8);
    let mut prior = None;
    for entry in a {
        let fields = entry.as_array().ok_or("label not array")?;
        check(fields.len() == 2, "label not pair")?;
        let i = fields[0].as_u64().ok_or("column not u64")? as usize;
        let s = fields[1].as_i64().ok_or("sign not integer")?;
        check(
            i < 18 && (s == 1 || s == -1) && prior.is_none_or(|p| p < i),
            "bad or unsorted label",
        )?;
        out.push((i, s as i8));
        prior = Some(i);
    }
    Ok(out)
}
fn row_id(row: &[(usize, i8)]) -> String {
    row.iter()
        .map(|(i, s)| format!("{i}:{s:+}"))
        .collect::<Vec<_>>()
        .join(",")
}
fn signed(base: &[Point], i: usize, sign: i8) -> Maybe {
    let p = Some(base[i]);
    if sign == 1 {
        p
    } else {
        minus(p)
    }
}
fn row_sum(base: &[Point], row: &[(usize, i8)]) -> Maybe {
    row.iter()
        .fold(None, |acc, &(i, s)| plus(acc, signed(base, i, s)))
}
fn four_sums(base: &[Point], row: &[(usize, i8)]) -> Vec<Maybe> {
    let mut out = Vec::with_capacity(70);
    for mask in 0u16..256 {
        if mask.count_ones() != 4 {
            continue;
        }
        let sum = row
            .iter()
            .enumerate()
            .filter(|(j, _)| mask & (1 << j) != 0)
            .fold(None, |acc, (_, &(i, s))| plus(acc, signed(base, i, s)));
        out.push(sum);
    }
    out
}
fn expected_base() -> Result<Vec<Point>, String> {
    let mut roots = 0;
    let mut out = Vec::new();
    for x in 0..P {
        if dickson(x, 32) != 0 {
            continue;
        }
        roots += 1;
        if let Some(y) = sqrt(rhs(x)) {
            check(y != 0, "unexpected zero ordinate in fixed m8 base")?;
            out.push(Point { x, y: y.min(P - y) });
        }
    }
    check(
        roots == 32 && out.len() == 18,
        "independent D32 root/lift count mismatch",
    )?;
    Ok(out)
}
fn census(census_bytes: &[u8]) -> Result<(Vec<Point>, BTreeMap<String, TruthRow>), String> {
    check(
        hash(census_bytes) == CENSUS_SHA256,
        "m8 census SHA-256 mismatch",
    )?;
    let value: Value = serde_json::from_slice(census_bytes).map_err(|e| e.to_string())?;
    check(
        value["schema"] == "m61-dickson-m8-census/v1" && value["status"] == "complete",
        "census schema/status mismatch",
    )?;
    for (name, expected) in [
        ("p", P),
        ("b", 32),
        ("curve_order", N),
        ("subgroup_prime", R),
        ("cofactor", 136),
        ("unique_rows", 1385),
    ] {
        equal_num(&value, name, expected)?;
    }
    let target = point(&value["residual"])?;
    check(
        target == (Point { x: 2228, y: 404 }),
        "census residual mismatch",
    )?;
    let base: Vec<Point> = arr(&value, "base")?
        .iter()
        .map(point)
        .collect::<Result<_, _>>()?;
    check(base == expected_base()?, "independent D32 base mismatch")?;
    let mut rows = BTreeMap::new();
    for entry in arr(&value, "rows")? {
        let row = labels(&entry["labels"])?;
        check(
            row_sum(&base, &row) == Some(target),
            "census row point sum mismatch",
        )?;
        let u = entry["section"]["b"][2]
            .as_u64()
            .ok_or("section u missing")?;
        check(u < P, "section u outside field")?;
        let id = row_id(&row);
        check(
            rows.insert(
                id,
                TruthRow {
                    four_sums: four_sums(&base, &row),
                    labels: row,
                    u,
                },
            )
            .is_none(),
            "duplicate census row",
        )?;
    }
    check(rows.len() == 1385, "census row count mismatch")?;
    Ok((base, rows))
}
fn rank(ids: &BTreeSet<String>, rows: &BTreeMap<String, TruthRow>) -> usize {
    let mut matrix = Vec::<[u64; 18]>::new();
    for id in ids {
        let mut row = [0u64; 18];
        for &(i, s) in &rows[id].labels {
            row[i] = if s == 1 { 1 } else { R - 1 };
        }
        matrix.push(row);
    }
    let mut r = 0;
    for c in 0..18 {
        let Some(pivot) = (r..matrix.len()).find(|&i| matrix[i][c] != 0) else {
            continue;
        };
        matrix.swap(r, pivot);
        let inv = pow_mod(matrix[r][c], R - 2, R);
        for value in matrix[r].iter_mut().skip(c) {
            *value = *value * inv % R;
        }
        for i in r + 1..matrix.len() {
            let v = matrix[i][c];
            if v != 0 {
                for j in c..18 {
                    matrix[i][j] = (matrix[i][j] + R - v * matrix[r][j] % R) % R;
                }
            }
        }
        r += 1;
    }
    r
}
fn pow_mod(mut a: u64, mut e: u64, modulus: u64) -> u64 {
    let mut z = 1;
    while e > 0 {
        if e & 1 != 0 {
            z = z * a % modulus;
        }
        e >>= 1;
        if e > 0 {
            a = a * a % modulus;
        }
    }
    z
}
fn coverage(ids: &BTreeSet<String>, rows: &BTreeMap<String, TruthRow>) -> usize {
    ids.iter()
        .flat_map(|id| rows[id].labels.iter().map(|(i, _)| *i))
        .collect::<BTreeSet<_>>()
        .len()
}
fn distinct_u(ids: &BTreeSet<String>, rows: &BTreeMap<String, TruthRow>) -> usize {
    ids.iter()
        .map(|id| rows[id].u)
        .collect::<BTreeSet<_>>()
        .len()
}
// The producer's BTreeSet<Row> orders numeric column/sign pairs, not their
// string renderings: lexical ordering would place column 10 before column 2.
fn ordered_ids(ids: &BTreeSet<String>, rows: &BTreeMap<String, TruthRow>) -> Vec<String> {
    let mut ordered: Vec<String> = ids.iter().cloned().collect();
    ordered.sort_by(|a, b| rows[a].labels.cmp(&rows[b].labels));
    ordered
}
fn receipt_ids(case: &Value, name: &str) -> Result<Vec<String>, String> {
    arr(case, name)?
        .iter()
        .map(|v| {
            v.as_str()
                .map(str::to_owned)
                .ok_or_else(|| format!("{name} entry not string"))
        })
        .collect()
}
fn verify(receipt_path: &str, census_path: &str) -> Result<Value, String> {
    let census_bytes = fs::read(census_path).map_err(|e| e.to_string())?;
    let (base, rows) = census(&census_bytes)?;
    let receipt_bytes = fs::read(receipt_path).map_err(|e| e.to_string())?;
    let receipt: Value = serde_json::from_slice(&receipt_bytes).map_err(|e| e.to_string())?;
    check(
        receipt["schema"] == "m8-filter-saturation/v1",
        "producer schema mismatch",
    )?;
    check(
        receipt["scope"] == "posthoc complete-census supply diagnostic; not a relation extractor",
        "producer scope mismatch",
    )?;
    equal_num(&receipt, "input_rows", 1385)?;
    equal_num(&receipt, "partition_count", 18)?;
    let cases = arr(&receipt, "cases")?;
    check(cases.len() == 6, "K case count mismatch")?;
    let mut global_unfiltered = 0usize;
    let mut partition_sums: Vec<(usize, String, Maybe)> = Vec::new();
    let mut partition_count = [0usize; 18];
    for (id, row) in &rows {
        for (seed, count) in partition_count.iter_mut().enumerate() {
            let mut used = [false; 8];
            let mut first = Vec::new();
            let mut valid = true;
            for &(i, s) in &row.labels {
                let position = (0..18)
                    .find(|&j| (5 * j + seed) % 18 == i)
                    .ok_or("schedule missing column")?;
                let chunk = position % 8;
                if used[chunk] {
                    valid = false;
                    break;
                }
                used[chunk] = true;
                if chunk < 4 {
                    first.push((i, s));
                }
            }
            if !valid || !used.iter().all(|v| *v) {
                continue;
            }
            check(first.len() == 4, "valid partition first half not four")?;
            global_unfiltered += 1;
            *count += 1;
            partition_sums.push((seed, id.clone(), row_sum(&base, &first)));
        }
    }
    check(
        global_unfiltered == 335,
        "fixed partition baseline must have 335 occurrences",
    )?;
    let mut summaries = Vec::new();
    for (j, &k) in K_VALUES.iter().enumerate() {
        let case = &cases[j];
        equal_num(case, "k", k)?;
        let mut roots = 0u64;
        let mut points = 0u64;
        for x in 0..P {
            if dickson(x, k) != 0 {
                continue;
            }
            roots += 1;
            let f = rhs(x);
            points += if f == 0 {
                1
            } else if pow_f(f, (P - 1) / 2) == 1 {
                2
            } else {
                0
            };
        }
        check(roots == k, format!("D{k} rational root count mismatch"))?;
        let mut hits = 0u64;
        let mut histogram = [0u64; 71];
        let mut eligible = BTreeSet::new();
        for (id, row) in &rows {
            let count = row.four_sums.iter().filter(|&&s| selected(s, k)).count();
            check(count <= 70, "four-subset count exceeded 70")?;
            hits += count as u64;
            histogram[count] += 1;
            if count > 0 {
                eligible.insert(id.clone());
            }
        }
        let mut selected_ids = BTreeSet::new();
        let mut occurrences = 0u64;
        let mut per_partition = [0u64; 18];
        for (seed, id, sum) in &partition_sums {
            if selected(*sum, k) {
                selected_ids.insert(id.clone());
                occurrences += 1;
                per_partition[*seed] += 1;
            }
        }
        check(
            selected_ids.is_subset(&eligible),
            format!("K={k} partition row absent from 70-subset union"),
        )?;
        let empty = per_partition.iter().filter(|&&v| v == 0).count();
        equal_num(case, "x_roots", roots)?;
        equal_num(case, "rational_filter_points", points)?;
        equal_float(case, "filter_density", points as f64 / N as f64)?;
        equal_num(
            case,
            "unfiltered_relation_occurrences",
            global_unfiltered as u64,
        )?;
        equal_float(
            case,
            "uniform_filter_occurrence_mean",
            global_unfiltered as f64 * points as f64 / N as f64,
        )?;
        for (name, value) in [
            ("selected_occurrences", occurrences),
            ("unique_rows", selected_ids.len() as u64),
            ("rank_mod_59", rank(&selected_ids, &rows) as u64),
            ("coverage", coverage(&selected_ids, &rows) as u64),
            ("distinct_u", distinct_u(&selected_ids, &rows) as u64),
            ("empty_partitions", empty as u64),
            ("full_census_70_subset_hits", hits),
            (
                "full_census_70_subset_unique_eligible",
                eligible.len() as u64,
            ),
            ("full_census_70_subset_rank", rank(&eligible, &rows) as u64),
            (
                "full_census_70_subset_coverage",
                coverage(&eligible, &rows) as u64,
            ),
            (
                "full_census_70_subset_distinct_u",
                distinct_u(&eligible, &rows) as u64,
            ),
        ] {
            equal_num(case, name, value)?;
        }
        let expected_hist: Vec<Value> = histogram
            .iter()
            .enumerate()
            .filter(|(_, v)| **v != 0)
            .map(|(h, v)| json!([h, v]))
            .collect();
        check(
            case["full_census_70_subset_hit_histogram"] == json!(expected_hist),
            format!("K={k} hit histogram mismatch"),
        )?;
        let expected_selected = ordered_ids(&selected_ids, &rows);
        let expected_eligible = ordered_ids(&eligible, &rows);
        check(
            receipt_ids(case, "selected_row_ids")? == expected_selected,
            format!("K={k} selected row IDs mismatch"),
        )?;
        check(
            receipt_ids(case, "full_eligible_row_ids")? == expected_eligible,
            format!("K={k} full eligible row IDs mismatch"),
        )?;
        summaries.push(json!({"k":k,"selected_rows":expected_selected.len(),"eligible_rows":expected_eligible.len(),"hits":hits,"rank":rank(&selected_ids,&rows)}));
    }
    check(
        global_unfiltered == partition_count.iter().sum::<usize>(),
        "partition total mismatch",
    )?;
    Ok(
        json!({"schema":"m8-filter-saturation-verifier/v1","passed":true,
        "census_sha256":hash(&census_bytes),"producer_sha256":hash(&receipt_bytes),
        "input_rows":rows.len(),"unfiltered_occurrences":global_unfiltered,"cases":summaries}),
    )
}
fn mutate_copy(input: &str, output: &str) -> Result<Value, String> {
    let bytes = fs::read(input).map_err(|e| e.to_string())?;
    let mut v: Value = serde_json::from_slice(&bytes).map_err(|e| e.to_string())?;
    let cases = arr(&v, "cases")?.clone();
    let j = cases
        .iter()
        .position(|c| {
            c["selected_row_ids"]
                .as_array()
                .is_some_and(|a| !a.is_empty())
        })
        .ok_or("no selected row available for mutation")?;
    let id = v["cases"][j]["selected_row_ids"][0]
        .as_str()
        .ok_or("selected ID not string")?
        .to_owned();
    let flipped = if id.contains(":+1") {
        id.replacen(":+1", ":-1", 1)
    } else {
        id.replacen(":-1", ":+1", 1)
    };
    check(flipped != id, "failed to change one sign")?;
    v["cases"][j]["selected_row_ids"][0] = json!(flipped);
    let mut f = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)
        .map_err(|e| e.to_string())?;
    let serialized = serde_json::to_vec(&v).map_err(|e| e.to_string())?;
    f.write_all(&serialized).map_err(|e| e.to_string())?;
    Ok(
        json!({"schema":"m8-filter-saturation-mutation/v1","changed_fields":1,"k":K_VALUES[j],"original_id":id,"mutated_id":flipped}),
    )
}
fn self_check() -> Result<Value, String> {
    let a = Point { x: 0, y: 2791 };
    let b = Point { x: 1, y: 1857 };
    check(on_curve(a) && on_curve(b), "self-check points not on curve")?;
    check(
        plus(Some(a), Some(b)) == Some(Point { x: 4109, y: 1627 }),
        "independent addition self-check failed",
    )?;
    check(
        plus(Some(a), minus(Some(a))).is_none(),
        "inverse cancellation self-check failed",
    )?;
    let roots = (0..P).filter(|&x| dickson(x, 64) == 0).count();
    check(roots == 64, "D64 roots self-check failed")?;
    Ok(
        json!({"schema":"m8-filter-saturation-verifier-selfcheck/v1","passed":true,"d64_roots":roots}),
    )
}
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn directed_four_subsets_number_seventy() {
        let base = expected_base().unwrap();
        let row: Vec<_> = (0..8).map(|i| (i, 1)).collect();
        assert_eq!(four_sums(&base, &row).len(), 70);
    }

    #[test]
    fn row_ids_use_numeric_tuple_order() {
        let first: Vec<_> = (2..10).map(|i| (i, 1)).collect();
        let second: Vec<_> = (10..18).map(|i| (i, 1)).collect();
        let first_id = row_id(&first);
        let second_id = row_id(&second);
        let rows = BTreeMap::from([
            (
                first_id.clone(),
                TruthRow {
                    labels: first,
                    u: 0,
                    four_sums: Vec::new(),
                },
            ),
            (
                second_id.clone(),
                TruthRow {
                    labels: second,
                    u: 0,
                    four_sums: Vec::new(),
                },
            ),
        ]);
        let ids = BTreeSet::from([first_id.clone(), second_id.clone()]);
        assert_eq!(ordered_ids(&ids, &rows), vec![first_id, second_id]);
    }
}
fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    let result=match args.as_slice() {
        [flag] if flag=="--self-check"=>self_check(),
        [flag,input,output] if flag=="--mutation-copy"=>mutate_copy(input,output),
        [receipt,census]=>verify(receipt,census),
        _=>err("usage: verifier --self-check | RECEIPT_JSON CENSUS_JSON | --mutation-copy RECEIPT_JSON NEW_OUTPUT_JSON"),
    };
    match result {
        Ok(v) => println!("{v}"),
        Err(e) => {
            eprintln!("M8_FILTER_SATURATION_VERIFY_ERROR {e}");
            std::process::exit(1);
        }
    }
}

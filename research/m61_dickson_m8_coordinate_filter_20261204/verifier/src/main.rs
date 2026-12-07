//! Independent exact replay for the D512 middle-sum experiment.
//! The producer's pair lists and group arithmetic are recomputed here; the
//! original source-frozen m8 census supplies an independent row-ID oracle.

use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::env;
use std::fs;

const P: i128 = 8191;
const K: usize = 512;
const R: u64 = 59;
const H: u64 = 136;
const CENSUS_SHA256: &str = "8aaa84d1abc6d8082348c9a62902377468d95e01661f1e0560af022b3d214cd1";
type Label = (u8, i8);
type Row = Vec<Label>;

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
struct Point {
    x: i128,
    y: i128,
}
type MaybePoint = Option<Point>;

fn modulo(x: i128) -> i128 {
    x.rem_euclid(P)
}
fn power(mut base: i128, mut exponent: u64, modulus: i128) -> i128 {
    let mut out = 1;
    while exponent != 0 {
        if exponent & 1 != 0 {
            out = out * base % modulus;
        }
        base = base * base % modulus;
        exponent >>= 1;
    }
    out
}
fn inverse(value: i128) -> i128 {
    let mut r0 = P;
    let mut r1 = modulo(value);
    let mut t0 = 0;
    let mut t1 = 1;
    while r1 != 0 {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (t0, t1) = (t1, t0 - q * t1);
    }
    assert_eq!(r0, 1, "noninvertible denominator");
    modulo(t0)
}
fn rhs(x: i128) -> i128 {
    modulo(x * x * x - 3 * x + 40)
}
fn on_curve(p: Point) -> bool {
    modulo(p.y * p.y) == rhs(p.x)
}
fn negate(p: MaybePoint) -> MaybePoint {
    p.map(|q| Point {
        x: q.x,
        y: modulo(-q.y),
    })
}
fn plus(a: MaybePoint, b: MaybePoint) -> MaybePoint {
    let (Some(a), Some(b)) = (a, b) else {
        return a.or(b);
    };
    if a.x == b.x && modulo(a.y + b.y) == 0 {
        return None;
    }
    let slope = if a.x == b.x {
        modulo((3 * a.x * a.x - 3) * inverse(2 * a.y))
    } else {
        modulo((b.y - a.y) * inverse(b.x - a.x))
    };
    let x = modulo(slope * slope - a.x - b.x);
    let y = modulo(slope * (a.x - x) - a.y);
    let out = Point { x, y };
    assert!(on_curve(out), "independent group result off curve");
    Some(out)
}
fn scalar(mut q: MaybePoint, mut n: u64) -> MaybePoint {
    let mut out = None;
    while n != 0 {
        if n & 1 != 0 {
            out = plus(out, q);
        }
        q = plus(q, q);
        n >>= 1;
    }
    out
}
fn dickson(mut x: i128, degree: usize) -> i128 {
    assert!(degree.is_power_of_two());
    for _ in 0..degree.trailing_zeros() {
        x = modulo(x * x - 2);
    }
    x
}
fn selected(p: MaybePoint) -> bool {
    p.is_some_and(|q| dickson(q.x, K) == 0)
}

fn field<'a>(v: &'a Value, name: &str) -> Result<&'a Value, String> {
    v.get(name).ok_or_else(|| format!("missing {name}"))
}
fn number(v: &Value, name: &str) -> Result<u64, String> {
    field(v, name)?
        .as_u64()
        .ok_or_else(|| format!("{name} must be u64"))
}
fn point(v: &Value) -> Result<Point, String> {
    let p = Point {
        x: number(v, "x")? as i128,
        y: number(v, "y")? as i128,
    };
    if p.x >= P || p.y >= P || !on_curve(p) {
        return Err("invalid point coordinates".into());
    }
    Ok(p)
}
fn row(v: &Value) -> Result<Row, String> {
    let a = v.as_array().ok_or("row must be array")?;
    if a.len() != 8 {
        return Err("row length differs from eight".into());
    }
    let mut out = Vec::with_capacity(8);
    for label in a {
        let pair = label.as_array().ok_or("label must be pair")?;
        if pair.len() != 2 {
            return Err("label length differs from two".into());
        }
        let i = pair[0].as_u64().ok_or("column must be integer")?;
        let sign = pair[1].as_i64().ok_or("sign must be integer")?;
        if i >= 18 || ![-1, 1].contains(&sign) {
            return Err("invalid row label".into());
        }
        out.push((i as u8, sign as i8));
    }
    if !out.windows(2).all(|w| w[0].0 < w[1].0) {
        return Err("row columns must be strictly sorted".into());
    }
    Ok(out)
}
fn rows(v: &Value) -> Result<BTreeSet<Row>, String> {
    let a = v.as_array().ok_or("rows must be array")?;
    let out: BTreeSet<_> = a.iter().map(row).collect::<Result<_, _>>()?;
    if out.len() != a.len() {
        return Err("duplicate rows in receipt".into());
    }
    Ok(out)
}
fn array4(v: &Value) -> Result<[u64; 4], String> {
    let a = v.as_array().ok_or("pair_sizes must be array")?;
    if a.len() != 4 {
        return Err("pair_sizes length differs from four".into());
    }
    Ok(std::array::from_fn(|i| a[i].as_u64().unwrap_or(u64::MAX)))
}
fn expect_number(v: &Value, name: &str, expected: u64) -> Result<(), String> {
    let observed = number(v, name)?;
    if observed != expected {
        Err(format!("{name}: {observed} != {expected}"))
    } else {
        Ok(())
    }
}
fn expect_rows(
    observed: &BTreeSet<Row>,
    expected: &BTreeSet<Row>,
    name: &str,
) -> Result<(), String> {
    if observed == expected {
        return Ok(());
    }
    let missing = expected.difference(observed).next();
    let extra = observed.difference(expected).next();
    Err(format!("{name} row-ID mismatch: observed={} expected={} first_missing={missing:?} first_extra={extra:?}",
        observed.len(),expected.len()))
}
fn row_sum(base: &[Point], labels: &Row) -> MaybePoint {
    labels.iter().fold(None, |acc, &(i, s)| {
        let p = Some(base[i as usize]);
        plus(acc, if s == 1 { p } else { negate(p) })
    })
}
fn signed_pairs(base: &[Point], a: &[u8], b: &[u8]) -> Vec<(MaybePoint, Row)> {
    let mut out = Vec::new();
    for &i in a {
        for &j in b {
            for si in [-1, 1] {
                for sj in [-1, 1] {
                    let p = if si == 1 {
                        Some(base[i as usize])
                    } else {
                        negate(Some(base[i as usize]))
                    };
                    let q = if sj == 1 {
                        Some(base[j as usize])
                    } else {
                        negate(Some(base[j as usize]))
                    };
                    out.push((plus(p, q), vec![(i, si), (j, sj)]));
                }
            }
        }
    }
    out
}
fn canonical(mut row: Row) -> Row {
    row.sort_unstable();
    row
}
fn rank(rows: &BTreeSet<Row>) -> usize {
    let mut matrix: Vec<[u64; 18]> = rows
        .iter()
        .map(|labels| {
            let mut a = [0; 18];
            for &(i, s) in labels {
                a[i as usize] = if s == 1 { 1 } else { R - 1 };
            }
            a
        })
        .collect();
    let mut pivot = 0;
    for c in 0..18 {
        let Some(i) = (pivot..matrix.len()).find(|&i| matrix[i][c] != 0) else {
            continue;
        };
        matrix.swap(i, pivot);
        let inv = power(matrix[pivot][c] as i128, R - 2, R as i128) as u64;
        for x in matrix[pivot].iter_mut().skip(c) {
            *x = *x * inv % R;
        }
        for i in pivot + 1..matrix.len() {
            let f = matrix[i][c];
            if f != 0 {
                for j in c..18 {
                    matrix[i][j] = (matrix[i][j] + R - f * matrix[pivot][j] % R) % R;
                }
            }
        }
        pivot += 1;
        if pivot == matrix.len() {
            break;
        }
    }
    pivot
}
fn solve_logs(rows: &BTreeSet<Row>) -> Result<[u64; 18], String> {
    let mut matrix: Vec<[u64; 19]> = rows
        .iter()
        .map(|labels| {
            let mut a = [0; 19];
            for &(i, s) in labels {
                a[i as usize] = if s == 1 { 1 } else { R - 1 };
            }
            a[18] = H % R;
            a
        })
        .collect();
    let mut pivot = 0;
    for c in 0..18 {
        let Some(i) = (pivot..matrix.len()).find(|&i| matrix[i][c] != 0) else {
            continue;
        };
        matrix.swap(i, pivot);
        let inv = power(matrix[pivot][c] as i128, R - 2, R as i128) as u64;
        for x in matrix[pivot].iter_mut().skip(c) {
            *x = *x * inv % R;
        }
        for i in 0..matrix.len() {
            if i == pivot {
                continue;
            }
            let f = matrix[i][c];
            if f != 0 {
                for j in c..=18 {
                    matrix[i][j] = (matrix[i][j] + R - f * matrix[pivot][j] % R) % R;
                }
            }
        }
        pivot += 1;
        if pivot == 18 {
            break;
        }
    }
    if pivot != 18 {
        return Err(format!("relation rank {pivot} differs from 18"));
    }
    if matrix
        .iter()
        .any(|r| r[..18].iter().all(|&v| v == 0) && r[18] != 0)
    {
        return Err("inconsistent base-log system".into());
    }
    Ok(std::array::from_fn(|i| matrix[i][18]))
}

#[derive(Clone)]
struct SeedCache {
    first: HashMap<MaybePoint, Vec<Row>>,
    right_a: Vec<(MaybePoint, Row)>,
    right_b: Vec<(MaybePoint, Row)>,
}

fn verify(receipt_path: &str, census_path: &str) -> Result<Value, String> {
    let census_bytes = fs::read(census_path).map_err(|e| e.to_string())?;
    let census_hash = format!("{:x}", Sha256::digest(&census_bytes));
    if census_hash != CENSUS_SHA256 {
        return Err(format!("census input hash mismatch: {census_hash}"));
    }
    let census: Value = serde_json::from_slice(&census_bytes).map_err(|e| e.to_string())?;
    let receipt_bytes = fs::read(receipt_path).map_err(|e| e.to_string())?;
    let receipt_hash = format!("{:x}", Sha256::digest(&receipt_bytes));
    let v: Value = serde_json::from_slice(&receipt_bytes).map_err(|e| e.to_string())?;
    if field(&v, "schema")?.as_str() != Some("m61-dickson-m8-coordinate-filter/v1") {
        return Err("producer schema mismatch".into());
    }
    for (name, value) in [
        ("p", 8191),
        ("base_degree", 32),
        ("filter_degree", 512),
        ("group_order", 8024),
        ("filter_x_roots", 512),
        ("filter_rational_points", 548),
    ] {
        expect_number(&v, name, value)?;
    }
    let g = point(field(&v, "residual")?)?;
    let q = point(field(&v, "held_out_q")?)?;
    if g != (Point { x: 2228, y: 404 }) || q != (Point { x: 2823, y: 3685 }) {
        return Err("registered coordinate inputs changed".into());
    }
    if scalar(Some(g), 59).is_some() || scalar(Some(q), 59).is_some() {
        return Err("registered residual/target outside r=59 subgroup".into());
    }
    let base: Vec<Point> = field(&census, "base")?
        .as_array()
        .ok_or("census base array missing")?
        .iter()
        .map(point)
        .collect::<Result<_, _>>()?;
    if base.len() != 18 {
        return Err("census base length mismatch".into());
    }
    if base.iter().any(|p| dickson(p.x, 32) != 0) {
        return Err("base is not on D32".into());
    }
    let mut group_order = 1u64;
    let mut roots = 0u64;
    let mut rational_t = 0u64;
    for x in 0..P {
        let f = rhs(x);
        let lifts = if f == 0 {
            1
        } else if power(f, ((P - 1) / 2) as u64, P) == 1 {
            2
        } else {
            0
        };
        group_order += lifts;
        if dickson(x, K) == 0 {
            roots += 1;
            rational_t += lifts;
        }
    }
    if (group_order, roots, rational_t) != (8024, 512, 548) {
        return Err("independent curve/order/filter count mismatch".into());
    }
    let mut truth = BTreeSet::new();
    let mut u_by_row = BTreeMap::new();
    for entry in field(&census, "rows")?
        .as_array()
        .ok_or("census rows missing")?
    {
        let labels = row(field(entry, "labels")?)?;
        let u = entry["section"]["b"][2]
            .as_u64()
            .ok_or("census section u missing")?;
        if row_sum(&base, &labels) != Some(g) {
            return Err("census row point sum mismatch".into());
        }
        truth.insert(labels.clone());
        u_by_row.insert(labels, u);
    }
    if truth.len() != 1385 || u_by_row.len() != 1385 {
        return Err("census unique row count mismatch".into());
    }
    let parts = field(&v, "partition_results")?
        .as_array()
        .ok_or("partition_results must be array")?;
    if parts.len() != 18 {
        return Err("partition count must be 18".into());
    }
    let mut all_rows = BTreeSet::new();
    let mut totals = [0u64; 6]; // tests, first, sign-blind, second, unfiltered, filtered
    let mut caches = Vec::new();
    for (seed, part) in parts.iter().enumerate() {
        expect_number(part, "seed", seed as u64)?;
        let mut chunks: [Vec<u8>; 8] = std::array::from_fn(|_| Vec::new());
        for position in 0..18 {
            chunks[position % 8].push(((5 * position + seed) % 18) as u8);
        }
        let chunk_of: HashMap<u8, usize> = chunks
            .iter()
            .enumerate()
            .flat_map(|(c, cols)| cols.iter().map(move |&i| (i, c)))
            .collect();
        let specs = [(0, 2), (1, 3), (4, 5), (6, 7)];
        let lists: Vec<_> = specs
            .iter()
            .map(|&(a, b)| signed_pairs(&base, &chunks[a], &chunks[b]))
            .collect();
        if array4(field(part, "pair_sizes")?)? != [24, 24, 16, 16]
            || lists.iter().map(Vec::len).collect::<Vec<_>>() != [24, 24, 16, 16]
        {
            return Err(format!("pair list sizes differ seed {seed}"));
        }
        let mut all_first: HashMap<MaybePoint, Vec<Row>> = HashMap::new();
        let mut first: HashMap<MaybePoint, Vec<Row>> = HashMap::new();
        let mut first_hits = 0u64;
        let mut sign_blind = 0u64;
        for (a, la) in &lists[0] {
            for (b, lb) in &lists[1] {
                let sum = plus(*a, *b);
                let labels = canonical(la.iter().chain(lb).copied().collect());
                all_first.entry(sum).or_default().push(labels.clone());
                let pass = selected(sum);
                if pass {
                    first_hits += 1;
                    first.entry(sum).or_default().push(labels);
                }
                if pass || selected(plus(*a, negate(*b))) {
                    sign_blind += 1;
                }
            }
        }
        let mut second_hits = 0u64;
        let mut unfiltered = BTreeSet::new();
        let mut filtered = BTreeSet::new();
        for (c, lc) in &lists[2] {
            for (d, ld) in &lists[3] {
                let want = plus(Some(g), negate(plus(*c, *d)));
                let right = canonical(lc.iter().chain(ld).copied().collect());
                if let Some(lefts) = all_first.get(&want) {
                    for left in lefts {
                        unfiltered.insert(canonical(left.iter().chain(&right).copied().collect()));
                    }
                }
                if selected(want) {
                    second_hits += 1;
                    if let Some(lefts) = first.get(&want) {
                        for left in lefts {
                            filtered
                                .insert(canonical(left.iter().chain(&right).copied().collect()));
                        }
                    }
                }
            }
        }
        let mut expected_all = BTreeSet::new();
        let mut expected = BTreeSet::new();
        for row in &truth {
            let used: BTreeSet<_> = row.iter().map(|&(i, _)| chunk_of[&i]).collect();
            if used.len() != 8 {
                continue;
            }
            expected_all.insert(row.clone());
            let left: Row = row
                .iter()
                .copied()
                .filter(|&(i, _)| chunk_of[&i] <= 3)
                .collect();
            if selected(row_sum(&base, &left)) {
                expected.insert(row.clone());
            }
        }
        expect_rows(
            &unfiltered,
            &expected_all,
            &format!("seed {seed} unfiltered census"),
        )?;
        expect_rows(
            &filtered,
            &expected,
            &format!("seed {seed} filtered census"),
        )?;
        let reported = rows(field(part, "rows")?)?;
        expect_rows(&reported, &filtered, &format!("seed {seed} receipt"))?;
        for (name, n) in [
            ("join_tests", 832),
            ("first_hits", first_hits),
            ("sign_blind_candidates", sign_blind),
            ("second_hits", second_hits),
            ("unfiltered_rows", unfiltered.len() as u64),
            ("filtered_rows", filtered.len() as u64),
        ] {
            expect_number(part, name, n)?;
        }
        totals[0] += 832;
        totals[1] += first_hits;
        totals[2] += sign_blind;
        totals[3] += second_hits;
        totals[4] += unfiltered.len() as u64;
        totals[5] += filtered.len() as u64;
        all_rows.extend(filtered);
        caches.push(SeedCache {
            first,
            right_a: lists[2].clone(),
            right_b: lists[3].clone(),
        });
    }
    let aggregate = field(&v, "aggregate")?;
    let reported = rows(field(aggregate, "rows")?)?;
    expect_rows(&reported, &all_rows, "aggregate receipt")?;
    for (name, n) in [
        ("join_tests", totals[0]),
        ("first_hits", totals[1]),
        ("sign_blind_candidates", totals[2]),
        ("second_hits", totals[3]),
        ("unfiltered_rows_with_multiplicity", totals[4]),
        ("filtered_rows_with_multiplicity", totals[5]),
        ("unique_rows", all_rows.len() as u64),
        ("rank", rank(&all_rows) as u64),
        (
            "coverage",
            all_rows
                .iter()
                .flat_map(|r| r.iter().map(|v| v.0))
                .collect::<BTreeSet<_>>()
                .len() as u64,
        ),
        (
            "distinct_u",
            all_rows
                .iter()
                .map(|r| u_by_row[r])
                .collect::<BTreeSet<_>>()
                .len() as u64,
        ),
    ] {
        expect_number(aggregate, name, n)?;
    }
    if totals[0] != 14976 {
        return Err("registered join-test cap changed".into());
    }
    let logs = solve_logs(&all_rows)?;
    for (i, &l) in logs.iter().enumerate() {
        if scalar(Some(g), l) != scalar(Some(base[i]), H) {
            return Err(format!("projected base log mismatch column {i}"));
        }
    }
    let target = field(&v, "target")?;
    let mut query_tests = 0u64;
    let mut actual_target = None;
    for (seed, cache) in caches.iter().enumerate() {
        let mut found = BTreeSet::new();
        for (c, lc) in &cache.right_a {
            for (d, ld) in &cache.right_b {
                query_tests += 1;
                let want = plus(Some(q), negate(plus(*c, *d)));
                if selected(want) {
                    if let Some(lefts) = cache.first.get(&want) {
                        for left in lefts {
                            found.insert(canonical(
                                left.iter().chain(lc).chain(ld).copied().collect(),
                            ));
                        }
                    }
                }
            }
        }
        if let Some(witness) = found.first() {
            actual_target = Some((seed, query_tests, found.len(), witness.clone()));
            break;
        }
    }
    let (seed, tests, count, witness) =
        actual_target.ok_or("held-out coordinate target missed all 18 partitions")?;
    if row_sum(&base, &witness) != Some(q) {
        return Err("target witness point sum mismatch".into());
    }
    let projected = witness.iter().fold(0u64, |acc, &(i, s)| {
        (acc + if s == 1 {
            logs[i as usize]
        } else {
            R - logs[i as usize]
        }) % R
    });
    let recovered = projected * power((H % R) as i128, R - 2, R as i128) as u64 % R;
    if scalar(Some(g), recovered) != Some(q) {
        return Err("target scalar point verification failed".into());
    }
    if recovered != 21 {
        return Err("held-out validation scalar mismatch".into());
    }
    expect_number(target, "first_hit_seed", seed as u64)?;
    expect_number(target, "query_join_tests_including_misses", tests)?;
    expect_number(target, "witness_count_at_seed", count as u64)?;
    expect_number(target, "recovered_log_mod_59", recovered)?;
    if row(field(target, "witness")?)? != witness {
        return Err("target witness ID mismatch".into());
    }
    Ok(
        json!({"schema":"m61-dickson-m8-coordinate-filter-verifier/v1","passed":true,
        "census_sha256":census_hash,"producer_receipt_sha256":receipt_hash,
        "partition_count":18,"join_tests":totals[0],"filtered_rows":all_rows.len(),
        "rank":18,"target_recovered_log_mod_59":recovered,
        "target_query_join_tests":tests}),
    )
}

fn mutate_one(input: &str, output: &str) -> Result<(), String> {
    let mut v: Value = serde_json::from_slice(&fs::read(input).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    let sign = v["aggregate"]["rows"][0][0][1]
        .as_i64()
        .ok_or("first aggregate sign missing")?;
    if ![-1, 1].contains(&sign) {
        return Err("invalid sign for mutation".into());
    }
    v["aggregate"]["rows"][0][0][1] = json!(-sign);
    fs::write(output, serde_json::to_vec(&v).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    println!(
        "{}",
        json!({"mutation":"aggregate.rows[0][0][1] sign flipped",
        "changed_fields":1,"row_id_mutation":true,
        "original_sign":sign,"mutated_sign":-sign,"output":output})
    );
    Ok(())
}

fn self_check() -> Result<(), String> {
    let a = Point { x: 0, y: 2791 };
    let b = Point { x: 1, y: 1857 };
    if !on_curve(a)
        || !on_curve(b)
        || plus(Some(a), Some(b)) != Some(Point { x: 4109, y: 1627 })
        || scalar(Some(Point { x: 2228, y: 404 }), 59).is_some()
        || (0..P).filter(|&x| dickson(x, K) == 0).count() != K
    {
        return Err("independent arithmetic self-check failed".into());
    }
    let valid = json!([
        [0, -1],
        [1, 1],
        [2, -1],
        [3, 1],
        [4, -1],
        [5, 1],
        [6, -1],
        [7, 1]
    ]);
    if row(&valid).is_err() {
        return Err("valid row parser self-check failed".into());
    }
    let mut bad_sign = valid.clone();
    bad_sign[0][1] = json!(2);
    let mut bad_column = valid.clone();
    bad_column[1][0] = json!(0);
    if row(&bad_sign).is_ok() || row(&bad_column).is_ok() {
        return Err("invalid row parser self-check accepted mutation".into());
    }
    println!(
        "{}",
        json!({"schema":"m61-dickson-m8-coordinate-filter-verifier-selfcheck/v1",
        "passed":true,"group_law":true,"d512_roots":K,"parser_mutations_rejected":2})
    );
    Ok(())
}

fn main() {
    let args: Vec<_> = env::args().skip(1).collect();
    let result=match args.as_slice() {
        [flag] if flag=="--self-check"=>self_check(),
        [receipt,census]=>verify(receipt,census).map(|v|println!("{v}")),
        [flag,receipt,output] if flag=="--mutation-copy"=>mutate_one(receipt,output),
        _=>Err("usage: verifier --self-check | <producer.stdout> <input_census.json> | --mutation-copy <producer.stdout> <out.json>".into()),
    };
    if let Err(e) = result {
        eprintln!("VERIFIER_ERROR {e}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn group_and_dickson_controls() {
        let a = Point { x: 0, y: 2791 };
        let b = Point { x: 1, y: 1857 };
        assert_eq!(plus(Some(a), Some(b)), Some(Point { x: 4109, y: 1627 }));
        assert_eq!(scalar(Some(Point { x: 2228, y: 404 }), 59), None);
        assert_eq!((0..P).filter(|&x| dickson(x, K) == 0).count(), 512);
    }
}

//! A toy 3SUM target-index tradeoff for Dickson-filtered m8 lists.
//! This intentionally builds every second middle sum: no fast extractor claim.
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs;

const P: u64 = 8191;
const K: u64 = 512;
const INPUT_SHA: &str = "8aaa84d1abc6d8082348c9a62902377468d95e01661f1e0560af022b3d214cd1";

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
struct Point {
    x: u64,
    y: u64,
}
type Maybe = Option<Point>;
type Row = Vec<(usize, i8)>;
#[derive(Clone)]
struct Entry {
    point: Maybe,
    row: Row,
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
        a = mul_f(a, a);
        e >>= 1;
    }
    z
}
fn neg(p: Maybe) -> Maybe {
    p.map(|q| Point {
        x: q.x,
        y: if q.y == 0 { 0 } else { P - q.y },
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
fn rhs(x: u64) -> u64 {
    add_f(sub_f(mul_f(mul_f(x, x), x), mul_f(3, x)), 40)
}
fn dickson(mut x: u64) -> u64 {
    for _ in 0..K.trailing_zeros() {
        x = sub_f(mul_f(x, x), 2);
    }
    x
}
fn pair_entries(base: &[Point], c: &[usize], d: &[usize]) -> Vec<Entry> {
    let mut out = Vec::new();
    for &i in c {
        for &j in d {
            for si in [-1, 1] {
                for sj in [-1, 1] {
                    let a = if si == 1 {
                        Some(base[i])
                    } else {
                        neg(Some(base[i]))
                    };
                    let b = if sj == 1 {
                        Some(base[j])
                    } else {
                        neg(Some(base[j]))
                    };
                    out.push(Entry {
                        point: plus(a, b),
                        row: sorted_row(&[(i, si), (j, sj)]),
                    });
                }
            }
        }
    }
    out
}
fn sorted_row(labels: &[(usize, i8)]) -> Row {
    let mut v = labels.to_vec();
    v.sort_unstable();
    assert!(v.windows(2).all(|w| w[0].0 < w[1].0));
    v
}
fn merge_rows(a: &Row, b: &Row) -> Row {
    let mut v = a.clone();
    v.extend(b);
    sorted_row(&v)
}
fn sum_row(base: &[Point], row: &Row) -> Maybe {
    row.iter().fold(None, |acc, (i, s)| {
        let q = if *s == 1 {
            Some(base[*i])
        } else {
            neg(Some(base[*i]))
        };
        plus(acc, q)
    })
}
fn row_id(row: &Row) -> String {
    row.iter()
        .map(|(i, s)| format!("{i}:{s:+}"))
        .collect::<Vec<_>>()
        .join(",")
}
fn point_json(p: Maybe) -> Value {
    match p {
        Some(q) => json!([q.x, q.y]),
        None => json!(null),
    }
}
fn query(
    base: &[Point],
    first: &[Entry],
    index: &HashMap<Maybe, Vec<Entry>>,
    target: Maybe,
) -> (usize, BTreeSet<Row>) {
    let mut occurrences = 0;
    let mut rows = BTreeSet::new();
    for f in first {
        let key = plus(target, neg(f.point));
        if let Some(matches) = index.get(&key) {
            for s in matches {
                let row = merge_rows(&f.row, &s.row);
                assert_eq!(sum_row(base, &row), target);
                rows.insert(row);
                occurrences += 1;
            }
        }
    }
    (occurrences, rows)
}
fn direct(
    base: &[Point],
    first: &[Entry],
    second: &[Entry],
    target: Maybe,
) -> (usize, BTreeSet<Row>) {
    let mut occurrences = 0;
    let mut rows = BTreeSet::new();
    for f in first {
        for s in second {
            if plus(f.point, s.point) == target {
                let row = merge_rows(&f.row, &s.row);
                assert_eq!(sum_row(base, &row), target);
                rows.insert(row);
                occurrences += 1;
            }
        }
    }
    (occurrences, rows)
}
fn field_points() -> Vec<Maybe> {
    let mut points = vec![None];
    for x in 0..P {
        let v = rhs(x);
        if v == 0 {
            points.push(Some(Point { x, y: 0 }));
        } else if pow_f(v, (P - 1) / 2) == 1 {
            let y = pow_f(v, (P + 1) / 4);
            assert_eq!(mul_f(y, y), v);
            points.push(Some(Point { x, y }));
            points.push(Some(Point { x, y: P - y }));
        }
    }
    assert_eq!(points.len(), 8024);
    points
}
fn main() {
    let path = std::env::args().nth(1).expect("census JSON path");
    if path == "--self-check" {
        assert_eq!(
            plus(Some(Point { x: 0, y: 2791 }), Some(Point { x: 1, y: 1857 })),
            Some(Point { x: 4109, y: 1627 })
        );
        assert_eq!((0..P).filter(|&x| dickson(x) == 0).count(), K as usize);
        println!("self_check=pass");
        return;
    }
    let bytes = fs::read(path).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&bytes)), INPUT_SHA);
    let value: Value = serde_json::from_slice(&bytes).unwrap();
    let base: Vec<Point> = value["base"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| Point {
            x: v["x"].as_u64().unwrap(),
            y: v["y"].as_u64().unwrap(),
        })
        .collect();
    assert_eq!(base.len(), 18);
    assert_eq!(value["rows"].as_array().unwrap().len(), 1385);
    let mut chunks: [Vec<usize>; 8] = std::array::from_fn(|_| Vec::new());
    for position in 0..18 {
        chunks[position % 8].push((5 * position) % 18);
    }
    let a = pair_entries(&base, &chunks[0], &chunks[2]);
    let b = pair_entries(&base, &chunks[1], &chunks[3]);
    let c = pair_entries(&base, &chunks[4], &chunks[5]);
    let d = pair_entries(&base, &chunks[6], &chunks[7]);
    assert_eq!([a.len(), b.len(), c.len(), d.len()], [24, 24, 16, 16]);
    let mut first = Vec::new();
    for x in &a {
        for y in &b {
            let point = plus(x.point, y.point);
            if point.is_some_and(|p| dickson(p.x) == 0) {
                first.push(Entry {
                    point,
                    row: merge_rows(&x.row, &y.row),
                });
            }
        }
    }
    let mut second = Vec::new();
    let mut index: HashMap<Maybe, Vec<Entry>> = HashMap::new();
    for x in &c {
        for y in &d {
            let item = Entry {
                point: plus(x.point, y.point),
                row: merge_rows(&x.row, &y.row),
            };
            index.entry(item.point).or_default().push(item.clone());
            second.push(item);
        }
    }
    assert_eq!(second.len(), 256);
    let residual = Some(Point { x: 2228, y: 404 });
    let held = Some(Point { x: 2823, y: 3685 });
    let (residual_occ, residual_rows) = query(&base, &first, &index, residual);
    let (held_occ, held_rows) = query(&base, &first, &index, held);
    let (residual_direct_occ, residual_direct_rows) = direct(&base, &first, &second, residual);
    let (held_direct_occ, held_direct_rows) = direct(&base, &first, &second, held);
    assert_eq!(residual_occ, residual_direct_occ);
    assert_eq!(residual_rows, residual_direct_rows);
    assert_eq!(held_occ, held_direct_occ);
    assert_eq!(held_rows, held_direct_rows);
    let mut expected = BTreeSet::new();
    let mut chunk = [0usize; 18];
    for (j, list) in chunks.iter().enumerate() {
        for &i in list {
            chunk[i] = j;
        }
    }
    for row in value["rows"].as_array().unwrap() {
        let labels: Row = row["labels"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| {
                (
                    v[0].as_u64().unwrap() as usize,
                    v[1].as_i64().unwrap() as i8,
                )
            })
            .collect();
        let mut used = [false; 8];
        let mut left = Vec::new();
        for &(i, s) in &labels {
            let z = chunk[i];
            if used[z] {
                break;
            }
            used[z] = true;
            if z < 4 {
                left.push((i, s));
            }
        }
        if !used.iter().all(|v| *v) {
            continue;
        }
        let left_point = sum_row(&base, &left);
        if left_point.is_some_and(|p| dickson(p.x) == 0) {
            expected.insert(labels);
        }
    }
    assert_eq!(residual_rows, expected);
    let mut targets: HashMap<Maybe, usize> = HashMap::new();
    for f in &first {
        for s in &second {
            *targets.entry(plus(f.point, s.point)).or_default() += 1;
        }
    }
    let mut histogram: BTreeMap<usize, usize> = BTreeMap::new();
    let points = field_points();
    for p in &points {
        *histogram.entry(*targets.get(p).unwrap_or(&0)).or_default() += 1;
    }
    assert_eq!(histogram.values().sum::<usize>(), points.len());
    assert_eq!(targets.get(&residual).copied().unwrap_or(0), residual_occ);
    assert_eq!(targets.get(&held).copied().unwrap_or(0), held_occ);
    let first_miss = points.iter().find(|p| !targets.contains_key(p)).copied();
    if let Some(miss) = first_miss {
        assert_eq!(query(&base, &first, &index, miss).0, 0);
    }
    println!(
        "{}",
        json!({
            "schema":"m8-target-index-scratch/v1",
            "seed":0,
            "k":K,
            "pair_list_sizes":[a.len(),b.len(),c.len(),d.len()],
            "pair_list_construction_additions":a.len()+b.len()+c.len()+d.len(),
            "first_middle_joins_and_predicates":a.len()*b.len(),
            "first_retained_occurrences":first.len(),
            "first_retained_distinct_points":first.iter().map(|e|e.point).collect::<std::collections::HashSet<_>>().len(),
            "second_middle_joins_and_index_entries":second.len(),
            "second_index_distinct_keys":index.len(),
            "indexed_key_probes_per_target":first.len(),
            "direct_control_tests_per_target":first.len()*second.len(),
            "full_target_coverage_tests":first.len()*second.len(),
            "target_group_size":points.len(),
            "reachable_targets":targets.len(),
            "target_multiplicity_histogram":histogram.into_iter().map(|(m,c)|json!([m,c])).collect::<Vec<_>>(),
            "residual_target":{"point":point_json(residual),"occurrences":residual_occ,"unique_rows":residual_rows.len(),
                "row_ids":residual_rows.iter().map(row_id).collect::<Vec<_>>()},
            "held_target":{"point":point_json(held),"occurrences":held_occ,"unique_rows":held_rows.len(),
                "row_ids":held_rows.iter().map(row_id).collect::<Vec<_>>()},
            "first_missing_target":first_miss.map(point_json),
            "scope":"explicit n^2 second-join index plus O(first-retained) probes per target; no fast cold target descent"
        })
    );
}

//! Explicit four-list coordinate filter on E40/F8191.
//! Every middle pair is enumerated; this is a finite cost/control study.
use serde_json::{json, Value};
use std::collections::{BTreeSet, HashMap};
use std::fs;

const P: u64 = 8191;
const K: u64 = 512;
const RANK_PRIME: u64 = 59;
const RESIDUAL: Point = Point { x: 2228, y: 404 };
const HELD_OUT_Q: Point = Point { x: 2823, y: 3685 };
const MAX_PARTITIONS: usize = 18;
const MAX_JOIN_TESTS: u64 = 14_976;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
struct Point {
    x: u64,
    y: u64,
}
type Maybe = Option<Point>;
type Label = (u8, i8);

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
    while e != 0 {
        if e & 1 != 0 {
            z = mul_f(z, a);
        }
        a = mul_f(a, a);
        e >>= 1;
    }
    z
}
fn neg(a: Maybe) -> Maybe {
    a.map(|v| Point {
        x: v.x,
        y: if v.y == 0 { 0 } else { P - v.y },
    })
}
fn add(a: Maybe, b: Maybe) -> Maybe {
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
fn dickson_pow2(mut x: u64, degree: u64) -> u64 {
    assert!(degree.is_power_of_two());
    for _ in 0..degree.trailing_zeros() {
        x = sub_f(mul_f(x, x), 2);
    }
    x
}
fn predicate(a: Maybe) -> bool {
    a.is_some_and(|v| dickson_pow2(v.x, K) == 0)
}
fn rhs(x: u64) -> u64 {
    add_f(sub_f(mul_f(mul_f(x, x), x), mul_f(3, x)), 40)
}

#[derive(Clone)]
struct Pair {
    point: Maybe,
    labels: [Label; 2],
}
fn pairs(base: &[Point], c1: &[u8], c2: &[u8]) -> Vec<Pair> {
    let mut out = Vec::new();
    for &i in c1 {
        for &j in c2 {
            for si in [-1, 1] {
                for sj in [-1, 1] {
                    let pi = if si == 1 {
                        Some(base[i as usize])
                    } else {
                        neg(Some(base[i as usize]))
                    };
                    let pj = if sj == 1 {
                        Some(base[j as usize])
                    } else {
                        neg(Some(base[j as usize]))
                    };
                    out.push(Pair {
                        point: add(pi, pj),
                        labels: [(i, si), (j, sj)],
                    });
                }
            }
        }
    }
    out
}
fn canonical(mut labels: Vec<Label>) -> Vec<Label> {
    labels.sort_unstable();
    labels
}
fn rank(rows: &BTreeSet<Vec<Label>>, cols: usize) -> usize {
    let mut m: Vec<Vec<u64>> = rows
        .iter()
        .map(|r| {
            let mut v = vec![0; cols];
            for &(i, s) in r {
                v[i as usize] = if s == 1 { 1 } else { RANK_PRIME - 1 };
            }
            v
        })
        .collect();
    let mut pivot = 0;
    for c in 0..cols {
        let Some(i) = (pivot..m.len()).find(|&i| m[i][c] != 0) else {
            continue;
        };
        m.swap(i, pivot);
        let inv = pow_mod(m[pivot][c], RANK_PRIME - 2, RANK_PRIME);
        for item in m[pivot].iter_mut().take(cols).skip(c) {
            *item = *item * inv % RANK_PRIME;
        }
        for i in pivot + 1..m.len() {
            let f = m[i][c];
            if f != 0 {
                for j in c..cols {
                    m[i][j] = (m[i][j] + RANK_PRIME - f * m[pivot][j] % RANK_PRIME) % RANK_PRIME;
                }
            }
        }
        pivot += 1;
        if pivot == m.len() {
            break;
        }
    }
    pivot
}
fn pow_mod(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut z = 1;
    while e > 0 {
        if e & 1 != 0 {
            z = z * a % p;
        }
        a = a * a % p;
        e >>= 1;
    }
    z
}
fn scalar(mut q: Maybe, mut n: u64) -> Maybe {
    let mut out = None;
    while n > 0 {
        if n & 1 != 0 {
            out = add(out, q);
        }
        q = add(q, q);
        n >>= 1;
    }
    out
}
fn solve_logs(rows: &BTreeSet<Vec<Label>>, cols: usize) -> Vec<u64> {
    let mut matrix: Vec<Vec<u64>> = rows
        .iter()
        .map(|labels| {
            let mut row = vec![0; cols + 1];
            for &(i, s) in labels {
                row[i as usize] = if s == 1 { 1 } else { RANK_PRIME - 1 };
            }
            row[cols] = 136 % RANK_PRIME;
            row
        })
        .collect();
    let mut pivot = 0;
    for col in 0..cols {
        let Some(i) = (pivot..matrix.len()).find(|&i| matrix[i][col] != 0) else {
            continue;
        };
        matrix.swap(i, pivot);
        let inv = pow_mod(matrix[pivot][col], RANK_PRIME - 2, RANK_PRIME);
        for item in matrix[pivot].iter_mut().take(cols + 1).skip(col) {
            *item = *item * inv % RANK_PRIME;
        }
        for i in 0..matrix.len() {
            if i == pivot {
                continue;
            }
            let factor = matrix[i][col];
            if factor != 0 {
                for j in col..=cols {
                    matrix[i][j] = (matrix[i][j] + RANK_PRIME
                        - factor * matrix[pivot][j] % RANK_PRIME)
                        % RANK_PRIME;
                }
            }
        }
        pivot += 1;
        if pivot == cols {
            break;
        }
    }
    assert_eq!(pivot, cols, "relation matrix is rank deficient");
    assert!(
        matrix
            .iter()
            .all(|row| row[..cols].iter().any(|&x| x != 0) || row[cols] == 0),
        "inconsistent relation equations"
    );
    matrix[..cols].iter().map(|row| row[cols]).collect()
}
fn parse_labels(row: &Value) -> Vec<Label> {
    row["labels"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| (v[0].as_u64().unwrap() as u8, v[1].as_i64().unwrap() as i8))
        .collect()
}
fn sum_labels(base: &[Point], labels: &[Label]) -> Maybe {
    labels.iter().fold(None, |acc, &(i, s)| {
        let p = Some(base[i as usize]);
        add(acc, if s == 1 { p } else { neg(p) })
    })
}

fn main() {
    let path = std::env::args()
        .nth(1)
        .expect("census JSON path or --self-check");
    if path == "--self-check" {
        assert_eq!(
            add(Some(Point { x: 0, y: 2791 }), Some(Point { x: 1, y: 1857 })),
            Some(Point { x: 4109, y: 1627 })
        );
        assert_eq!(scalar(Some(RESIDUAL), 59), None);
        assert_eq!((0..P).filter(|&x| dickson_pow2(x, K) == 0).count(), 512);
        println!("self_check=pass p={P} K={K} max_partitions={MAX_PARTITIONS} max_join_tests={MAX_JOIN_TESTS}");
        return;
    }
    let data: Value = serde_json::from_slice(&fs::read(path).unwrap()).unwrap();
    let base: Vec<Point> = data["base"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| Point {
            x: v["x"].as_u64().unwrap(),
            y: v["y"].as_u64().unwrap(),
        })
        .collect();
    let truth: BTreeSet<Vec<Label>> = data["rows"]
        .as_array()
        .unwrap()
        .iter()
        .map(parse_labels)
        .collect();
    let residual = Some(RESIDUAL);
    assert_eq!(base.len(), 18);
    assert_eq!(truth.len(), 1385);
    let mut filter_points = 0;
    let mut filter_x = 0;
    for x in 0..P {
        if dickson_pow2(x, K) == 0 {
            filter_x += 1;
            let f = rhs(x);
            filter_points += if f == 0 {
                1
            } else if pow_f(f, (P - 1) / 2) == 1 {
                2
            } else {
                0
            };
        }
    }
    let mut all_emitted = BTreeSet::new();
    let mut total_tests = 0u64;
    let mut total_first_hits = 0usize;
    let mut total_second_hits = 0usize;
    let mut retained_first_by_seed = Vec::new();
    let mut second_lists_by_seed = Vec::new();
    let mut total_resultant_candidates = 0usize;
    let mut total_unfiltered_rows = 0usize;
    let mut total_filtered_rows = 0usize;
    let mut partition_results = Vec::new();
    for seed in 0..MAX_PARTITIONS {
        let mut chunks: [Vec<u8>; 8] = std::array::from_fn(|_| Vec::new());
        // All eighteen cyclic rotations of one fixed coprime ordering.
        for position in 0..18 {
            chunks[position % 8].push(((5 * position + seed) % 18) as u8);
        }
        let pair_specs = [(0, 2), (1, 3), (4, 5), (6, 7)];
        let lists: Vec<Vec<Pair>> = pair_specs
            .iter()
            .map(|&(i, j)| pairs(&base, &chunks[i], &chunks[j]))
            .collect();
        let mut first: HashMap<Maybe, Vec<Vec<Label>>> = HashMap::new();
        let mut unfiltered: HashMap<Maybe, Vec<Vec<Label>>> = HashMap::new();
        let mut first_hits = 0;
        let mut resultant_candidates = 0;
        for a in &lists[0] {
            for b in &lists[1] {
                let s = add(a.point, b.point);
                let labels = canonical(a.labels.into_iter().chain(b.labels).collect());
                unfiltered.entry(s).or_default().push(labels.clone());
                let pass = predicate(s);
                if pass {
                    first_hits += 1;
                    first.entry(s).or_default().push(labels);
                }
                if pass || predicate(add(a.point, neg(b.point))) {
                    resultant_candidates += 1;
                }
            }
        }
        let mut second_hits = 0;
        let mut emitted = BTreeSet::new();
        let mut unfiltered_rows = BTreeSet::new();
        for c in &lists[2] {
            for d in &lists[3] {
                let s = add(c.point, d.point);
                let want = add(residual, neg(s));
                let right = canonical(c.labels.into_iter().chain(d.labels).collect());
                if let Some(lefts) = unfiltered.get(&want) {
                    for left in lefts {
                        unfiltered_rows.insert(canonical(
                            left.iter().copied().chain(right.iter().copied()).collect(),
                        ));
                    }
                }
                if predicate(want) {
                    second_hits += 1;
                    if let Some(lefts) = first.get(&want) {
                        for left in lefts {
                            emitted.insert(canonical(
                                left.iter().copied().chain(right.iter().copied()).collect(),
                            ));
                        }
                    }
                }
            }
        }
        let mut expected_unfiltered = BTreeSet::new();
        let mut expected = BTreeSet::new();
        for row in &truth {
            let mut left = Vec::new();
            let mut used = [false; 8];
            let mut valid = true;
            for &(i, s) in row {
                let chunk = chunks.iter().position(|c| c.contains(&i)).unwrap();
                if used[chunk] {
                    valid = false;
                    break;
                }
                used[chunk] = true;
                if chunk <= 3 {
                    left.push((i, s));
                }
            }
            if valid && used.iter().all(|v| *v) {
                expected_unfiltered.insert(row.clone());
                if predicate(sum_labels(&base, &left)) {
                    expected.insert(row.clone());
                }
            }
        }
        assert_eq!(
            unfiltered_rows, expected_unfiltered,
            "unfiltered mismatch seed {seed}"
        );
        assert_eq!(emitted, expected, "filtered mismatch seed {seed}");
        for row in &emitted {
            assert_eq!(sum_labels(&base, row), residual);
        }
        let tests = (lists[0].len() * lists[1].len() + lists[2].len() * lists[3].len()) as u64;
        total_tests += tests;
        total_first_hits += first_hits;
        total_second_hits += second_hits;
        total_resultant_candidates += resultant_candidates;
        total_unfiltered_rows += unfiltered_rows.len();
        total_filtered_rows += emitted.len();
        partition_results.push(json!({
            "seed":seed,"pair_sizes":lists.iter().map(Vec::len).collect::<Vec<_>>(),
            "join_tests":tests,"first_hits":first_hits,
            "sign_blind_candidates":resultant_candidates,
            "second_hits":second_hits,"unfiltered_rows":unfiltered_rows.len(),
            "filtered_rows":emitted.len(),"rows":emitted.iter().collect::<Vec<_>>()
        }));
        all_emitted.extend(emitted.iter().cloned());
        retained_first_by_seed.push(first);
        second_lists_by_seed.push((lists[2].clone(), lists[3].clone()));
    }
    assert_eq!(total_tests, MAX_JOIN_TESTS, "join cap changed");
    let coverage = all_emitted
        .iter()
        .flat_map(|r| r.iter().map(|v| v.0))
        .collect::<BTreeSet<_>>()
        .len();
    let u_by_row: HashMap<Vec<Label>, u64> = data["rows"]
        .as_array()
        .unwrap()
        .iter()
        .map(|row| (parse_labels(row), row["section"]["b"][2].as_u64().unwrap()))
        .collect();
    let distinct_u = all_emitted
        .iter()
        .map(|row| u_by_row[row])
        .collect::<BTreeSet<_>>()
        .len();
    let logs = solve_logs(&all_emitted, base.len());
    for (i, &log) in logs.iter().enumerate() {
        assert_eq!(
            scalar(residual, log),
            scalar(Some(base[i]), 136),
            "base log verification failed at column {i}"
        );
    }
    let mut query_tests = 0u64;
    let mut found_target = false;
    let mut target_result = Value::Null;
    for (seed, (first, (cs, ds))) in retained_first_by_seed
        .iter()
        .zip(second_lists_by_seed.iter())
        .enumerate()
    {
        let mut found = BTreeSet::new();
        for c in cs {
            for d in ds {
                query_tests += 1;
                let want = add(Some(HELD_OUT_Q), neg(add(c.point, d.point)));
                if predicate(want) {
                    if let Some(lefts) = first.get(&want) {
                        for left in lefts {
                            found.insert(canonical(
                                left.iter()
                                    .copied()
                                    .chain(c.labels)
                                    .chain(d.labels)
                                    .collect(),
                            ));
                        }
                    }
                }
            }
        }
        if let Some(witness) = found.first() {
            assert_eq!(sum_labels(&base, witness), Some(HELD_OUT_Q));
            let projected = witness.iter().fold(0u64, |acc, &(i, s)| {
                (acc + if s == 1 {
                    logs[i as usize]
                } else {
                    RANK_PRIME - logs[i as usize]
                }) % RANK_PRIME
            });
            let recovered =
                projected * pow_mod(136 % RANK_PRIME, RANK_PRIME - 2, RANK_PRIME) % RANK_PRIME;
            assert_eq!(scalar(residual, recovered), Some(HELD_OUT_Q));
            assert_eq!(
                recovered,
                257 % RANK_PRIME,
                "planted scalar validation failed"
            );
            target_result = json!({"first_hit_seed":seed,
                "query_join_tests_including_misses":query_tests,
                "witness_count_at_seed":found.len(),"witness":witness,
                "recovered_log_mod_59":recovered});
            found_target = true;
            break;
        }
    }
    assert!(
        found_target,
        "held-out query missed all {MAX_PARTITIONS} partitions"
    );
    assert!(query_tests <= 18 * 256, "target query cap exceeded");
    println!(
        "{}",
        json!({
            "schema":"m61-dickson-m8-coordinate-filter/v1", "p":P,
            "base_degree":32,"filter_degree":K,"group_order":8024,
            "filter_x_roots":filter_x,"filter_rational_points":filter_points,
            "residual":{"x":RESIDUAL.x,"y":RESIDUAL.y},
            "held_out_q":{"x":HELD_OUT_Q.x,"y":HELD_OUT_Q.y},
            "partition_results":partition_results,
            "aggregate":{"join_tests":total_tests,"first_hits":total_first_hits,
                "sign_blind_candidates":total_resultant_candidates,
                "second_hits":total_second_hits,"unfiltered_rows_with_multiplicity":total_unfiltered_rows,
                "filtered_rows_with_multiplicity":total_filtered_rows,
                "unique_rows":all_emitted.len(),"rank":rank(&all_emitted,base.len()),
                "coverage":coverage,"distinct_u":distinct_u,
                "rows":all_emitted.iter().collect::<Vec<_>>()},
            "target":target_result,
            "method":"explicit pair-of-pair enumeration before nonhomomorphic coordinate filtering"
        })
    );
}

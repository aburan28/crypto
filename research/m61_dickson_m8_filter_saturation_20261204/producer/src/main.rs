//! Exact posthoc supply diagnostic for several dyadic Dickson filters.
//! It scans the committed complete census; it is not a relation extractor.
use serde_json::{json, Value};
use std::collections::BTreeSet;
use std::fs;

const P: u64 = 8191;
const N: u64 = 8024;
const R: u64 = 59;
const K_VALUES: [u64; 6] = [64, 128, 256, 512, 1024, 2048];

#[derive(Clone, Copy, Eq, PartialEq, Debug)]
struct Point {
    x: u64,
    y: u64,
}
type Maybe = Option<Point>;
type Row = Vec<(usize, i64)>;
fn row_id(row: &Row) -> String {
    row.iter()
        .map(|(i, s)| format!("{i}:{s:+}"))
        .collect::<Vec<_>>()
        .join(",")
}
fn fadd(a: u64, b: u64) -> u64 {
    (a + b) % P
}
fn fsub(a: u64, b: u64) -> u64 {
    (a + P - b) % P
}
fn fmul(a: u64, b: u64) -> u64 {
    a * b % P
}
fn fpow(mut a: u64, mut e: u64, m: u64) -> u64 {
    let mut out = 1;
    while e > 0 {
        if e & 1 != 0 {
            out = out * a % m;
        }
        a = a * a % m;
        e >>= 1;
    }
    out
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
    if a.x == b.x && fadd(a.y, b.y) == 0 {
        return None;
    }
    let slope = if a.x == b.x {
        fmul(
            fsub(fmul(3, fmul(a.x, a.x)), 3),
            fpow(fmul(2, a.y), P - 2, P),
        )
    } else {
        fmul(fsub(b.y, a.y), fpow(fsub(b.x, a.x), P - 2, P))
    };
    let x = fsub(fsub(fmul(slope, slope), a.x), b.x);
    let y = fsub(fmul(slope, fsub(a.x, x)), a.y);
    Some(Point { x, y })
}
fn rhs(x: u64) -> u64 {
    fadd(fsub(fmul(fmul(x, x), x), fmul(3, x)), 40)
}
fn dickson(mut x: u64, k: u64) -> u64 {
    assert!(k.is_power_of_two());
    for _ in 0..k.trailing_zeros() {
        x = fsub(fmul(x, x), 2);
    }
    x
}
fn point_sum(base: &[Point], labels: &[(usize, i64)]) -> Maybe {
    labels.iter().fold(None, |acc, &(i, s)| {
        let p = Some(base[i]);
        add(acc, if s == 1 { p } else { neg(p) })
    })
}
fn rank(rows: &BTreeSet<Row>, width: usize) -> usize {
    let mut m: Vec<Vec<u64>> = rows
        .iter()
        .map(|labels| {
            let mut r = vec![0; width];
            for &(i, s) in labels {
                r[i] = if s == 1 { 1 } else { R - 1 };
            }
            r
        })
        .collect();
    let mut pivot = 0;
    for c in 0..width {
        let Some(i) = (pivot..m.len()).find(|&i| m[i][c] != 0) else {
            continue;
        };
        m.swap(i, pivot);
        let inv = fpow(m[pivot][c], R - 2, R);
        for j in c..width {
            m[pivot][j] = m[pivot][j] * inv % R;
        }
        for i in pivot + 1..m.len() {
            let f = m[i][c];
            if f != 0 {
                for j in c..width {
                    m[i][j] = (m[i][j] + R - f * m[pivot][j] % R) % R;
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
fn main() {
    let path = std::env::args().nth(1).expect("census JSON path");
    if path == "--self-check" {
        assert_eq!(
            add(Some(Point { x: 0, y: 2791 }), Some(Point { x: 1, y: 1857 })),
            Some(Point { x: 4109, y: 1627 })
        );
        assert_eq!((0..P).filter(|&x| dickson(x, 512) == 0).count(), 512);
        println!("self_check=pass p={P} k_values={K_VALUES:?}");
        return;
    }
    let value: Value = serde_json::from_slice(&fs::read(path).unwrap()).unwrap();
    let base: Vec<Point> = value["base"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| Point {
            x: v["x"].as_u64().unwrap(),
            y: v["y"].as_u64().unwrap(),
        })
        .collect();
    let rows: Vec<(Row, u64)> = value["rows"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| {
            let labels = v["labels"]
                .as_array()
                .unwrap()
                .iter()
                .map(|q| (q[0].as_u64().unwrap() as usize, q[1].as_i64().unwrap()))
                .collect();
            (labels, v["section"]["b"][2].as_u64().unwrap())
        })
        .collect();
    assert_eq!((base.len(), rows.len()), (18, 1385));
    let residual = Some(Point { x: 2228, y: 404 });
    for (labels, _) in &rows {
        assert_eq!(labels.len(), 8);
        assert!(labels.windows(2).all(|w| w[0].0 < w[1].0));
        assert!(labels
            .iter()
            .all(|(i, s)| *i < base.len() && (*s == 1 || *s == -1)));
        assert_eq!(point_sum(&base, labels), residual);
    }
    let mut t_roots = [0usize; K_VALUES.len()];
    let mut t_points = [0usize; K_VALUES.len()];
    for x in 0..P {
        let v = rhs(x);
        let lifts = if v == 0 {
            1
        } else if fpow(v, (P - 1) / 2, P) == 1 {
            2
        } else {
            0
        };
        for (j, k) in K_VALUES.iter().enumerate() {
            if dickson(x, *k) == 0 {
                t_roots[j] += 1;
                t_points[j] += lifts;
            }
        }
    }
    for (j, k) in K_VALUES.iter().enumerate() {
        assert_eq!(t_roots[j], *k as usize);
    }
    let mut selected: Vec<BTreeSet<Row>> = vec![BTreeSet::new(); K_VALUES.len()];
    let mut occurrences = [0usize; K_VALUES.len()];
    let mut unfiltered = 0usize;
    let mut empty_partitions = [0usize; K_VALUES.len()];
    for seed in 0..18 {
        let mut chunk = [0usize; 18];
        for position in 0..18 {
            chunk[(5 * position + seed) % 18] = position % 8;
        }
        let mut seed_hits = [0usize; K_VALUES.len()];
        for (labels, _) in &rows {
            let mut used = [false; 8];
            let mut left = Vec::new();
            let mut valid = true;
            for &(col, sign) in labels {
                let c = chunk[col];
                if used[c] {
                    valid = false;
                    break;
                }
                used[c] = true;
                if c < 4 {
                    left.push((col, sign));
                }
            }
            if !valid || !used.iter().all(|x| *x) {
                continue;
            }
            unfiltered += 1;
            assert_eq!(point_sum(&base, labels), residual);
            let sum = point_sum(&base, &left);
            for (j, k) in K_VALUES.iter().enumerate() {
                if sum.is_some_and(|s| dickson(s.x, *k) == 0) {
                    occurrences[j] += 1;
                    seed_hits[j] += 1;
                    selected[j].insert(labels.clone());
                }
            }
        }
        for j in 0..K_VALUES.len() {
            if seed_hits[j] == 0 {
                empty_partitions[j] += 1;
            }
        }
    }
    assert_eq!(unfiltered, 335);
    let mut all_subset_eligible: Vec<BTreeSet<Row>> = vec![BTreeSet::new(); K_VALUES.len()];
    let mut all_subset_hits = [0usize; K_VALUES.len()];
    let mut eligible_hist: Vec<Vec<usize>> = vec![vec![0; 71]; K_VALUES.len()];
    for (labels, _) in &rows {
        assert_eq!(labels.len(), 8);
        let mut row_hits = [0usize; K_VALUES.len()];
        for mask in 0u16..256 {
            if mask.count_ones() != 4 {
                continue;
            }
            let left: Vec<(usize, i64)> = labels
                .iter()
                .enumerate()
                .filter(|(j, _)| mask & (1 << j) != 0)
                .map(|(_, v)| *v)
                .collect();
            let sum = point_sum(&base, &left);
            for (j, k) in K_VALUES.iter().enumerate() {
                if sum.is_some_and(|s| dickson(s.x, *k) == 0) {
                    row_hits[j] += 1;
                    all_subset_hits[j] += 1;
                    all_subset_eligible[j].insert(labels.clone());
                }
            }
        }
        for j in 0..K_VALUES.len() {
            assert!(row_hits[j] <= 70);
            eligible_hist[j][row_hits[j]] += 1;
        }
    }
    let cases: Vec<Value> = K_VALUES
        .iter()
        .enumerate()
        .map(|(j, k)| {
            assert!(selected[j].is_subset(&all_subset_eligible[j]));
            let coverage = selected[j]
                .iter()
                .flat_map(|r| r.iter().map(|(i, _)| *i))
                .collect::<BTreeSet<_>>()
                .len();
            let distinct_u = selected[j]
                .iter()
                .map(|row| rows.iter().find(|(r, _)| r == row).unwrap().1)
                .collect::<BTreeSet<_>>()
                .len();
            let full_eligible_u = all_subset_eligible[j]
                .iter()
                .map(|row| rows.iter().find(|(r, _)| r == row).unwrap().1)
                .collect::<BTreeSet<_>>()
                .len();
            let full_eligible_coverage = all_subset_eligible[j]
                .iter()
                .flat_map(|r| r.iter().map(|(i, _)| *i))
                .collect::<BTreeSet<_>>()
                .len();
            let hit_hist: Vec<Value> = eligible_hist[j]
                .iter()
                .enumerate()
                .filter(|(_, v)| **v != 0)
                .map(|(hits, count)| json!([hits, count]))
                .collect();
            json!({"k":k,"x_roots":t_roots[j],"rational_filter_points":t_points[j],
            "filter_density":t_points[j] as f64/N as f64,
            "unfiltered_relation_occurrences":unfiltered,
            "uniform_filter_occurrence_mean":unfiltered as f64*t_points[j] as f64/N as f64,
            "selected_occurrences":occurrences[j],"unique_rows":selected[j].len(),
            "rank_mod_59":rank(&selected[j],base.len()),"coverage":coverage,
            "distinct_u":distinct_u,"empty_partitions":empty_partitions[j],
            "selected_row_ids":selected[j].iter().map(row_id).collect::<Vec<_>>(),
            "full_census_70_subset_hits":all_subset_hits[j],
            "full_census_70_subset_unique_eligible":all_subset_eligible[j].len(),
            "full_census_70_subset_rank":rank(&all_subset_eligible[j],base.len()),
            "full_census_70_subset_coverage":full_eligible_coverage,
            "full_census_70_subset_distinct_u":full_eligible_u,
            "full_census_70_subset_hit_histogram":hit_hist,
            "full_eligible_row_ids":all_subset_eligible[j].iter().map(row_id).collect::<Vec<_>>()})
        })
        .collect();
    println!(
        "{}",
        json!({"schema":"m8-filter-saturation/v1",
        "input_rows":rows.len(),"partition_count":18,
        "scope":"posthoc complete-census supply diagnostic; not a relation extractor",
        "cases":cases})
    );
}

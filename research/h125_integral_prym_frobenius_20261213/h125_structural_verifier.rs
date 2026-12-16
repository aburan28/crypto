use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct Point {
    x: u64,
    y: u64,
}

#[derive(Clone, Debug)]
struct Row {
    point: Point,
    counts: [u64; 3],
    traces: [i64; 3],
    e2: i64,
    e3: i64,
    feature: (u8, u8),
}

#[derive(Clone, Debug)]
struct CostRow {
    point: Point,
    counts: [u64; 16],
}

fn parse_u64(value: &str, field: &str) -> Result<u64, String> {
    value
        .parse()
        .map_err(|_| format!("invalid {field}: {value}"))
}

fn parse_i64(value: &str, field: &str) -> Result<i64, String> {
    value
        .parse()
        .map_err(|_| format!("invalid {field}: {value}"))
}

fn add_mod(x: u64, y: u64, p: u64) -> u64 {
    ((x as u128 + y as u128) % p as u128) as u64
}

fn mul_mod(x: u64, y: u64, p: u64) -> u64 {
    ((x as u128 * y as u128) % p as u128) as u64
}

fn on_curve(point: Point, p: u64, a: u64, b: u64) -> bool {
    mul_mod(point.y, point.y, p)
        == add_mod(
            add_mod(
                mul_mod(point.x, mul_mod(point.x, point.x, p), p),
                mul_mod(a, point.x, p),
                p,
            ),
            b,
            p,
        )
}

fn enumerate_points(p: u64, a: u64, b: u64) -> BTreeSet<Point> {
    let mut output = BTreeSet::new();
    for x in 0..p {
        for y in 0..p {
            let point = Point { x, y };
            if on_curve(point, p, a, b) {
                output.insert(point);
            }
        }
    }
    output
}

fn parse_features(path: &str) -> Result<Vec<Row>, String> {
    let input = fs::read_to_string(path).map_err(|error| error.to_string())?;
    let mut lines = input.lines();
    let header =
        "curve_id\tx\ty\tcount0\tcount1\tcount2\ttau0\ttau1\ttau2\te2\te3\tfeature_a\tfeature_b";
    if lines.next() != Some(header) {
        return Err("feature header mismatch".to_string());
    }
    let mut rows = Vec::new();
    for (index, line) in lines.enumerate() {
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() != 13 {
            return Err(format!("row {} column count mismatch", index + 2));
        }
        if columns[0] != "h125-fp157-a1-b4-r151" {
            return Err(format!("unexpected curve identity at row {}", index + 2));
        }
        rows.push(Row {
            point: Point {
                x: parse_u64(columns[1], "x")?,
                y: parse_u64(columns[2], "y")?,
            },
            counts: [
                parse_u64(columns[3], "count0")?,
                parse_u64(columns[4], "count1")?,
                parse_u64(columns[5], "count2")?,
            ],
            traces: [
                parse_i64(columns[6], "tau0")?,
                parse_i64(columns[7], "tau1")?,
                parse_i64(columns[8], "tau2")?,
            ],
            e2: parse_i64(columns[9], "e2")?,
            e3: parse_i64(columns[10], "e3")?,
            feature: (
                parse_u64(columns[11], "feature_a")? as u8,
                parse_u64(columns[12], "feature_b")? as u8,
            ),
        });
    }
    Ok(rows)
}

fn parse_costs(path: &str) -> Result<Vec<CostRow>, String> {
    let input = fs::read_to_string(path).map_err(|error| error.to_string())?;
    let mut lines = input.lines();
    let header = "curve_id\tx\ty\tfield_add_sub\tfield_mul\tfield_inv\tfield_pow_mul\tgroup_add\tgroup_double\tbase_points_visited\tcube_table_lookups\tscale_field_add_sub\tscale_field_mul\tscale_field_inv\tscale_field_pow_mul\tscale_group_add\tscale_group_double\tscale_base_points_visited\tscale_cube_table_lookups";
    if lines.next() != Some(header) {
        return Err("cost header mismatch".to_string());
    }
    let mut rows = Vec::new();
    for (index, line) in lines.enumerate() {
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() != 19 {
            return Err(format!("cost row {} column count mismatch", index + 2));
        }
        if columns[0] != "h125-fp157-a1-b4-r151" {
            return Err(format!(
                "unexpected cost curve identity at row {}",
                index + 2
            ));
        }
        rows.push(CostRow {
            point: Point {
                x: parse_u64(columns[1], "cost x")?,
                y: parse_u64(columns[2], "cost y")?,
            },
            counts: [
                parse_u64(columns[3], "field_add_sub")?,
                parse_u64(columns[4], "field_mul")?,
                parse_u64(columns[5], "field_inv")?,
                parse_u64(columns[6], "field_pow_mul")?,
                parse_u64(columns[7], "group_add")?,
                parse_u64(columns[8], "group_double")?,
                parse_u64(columns[9], "base_points_visited")?,
                parse_u64(columns[10], "cube_table_lookups")?,
                parse_u64(columns[11], "scale_field_add_sub")?,
                parse_u64(columns[12], "scale_field_mul")?,
                parse_u64(columns[13], "scale_field_inv")?,
                parse_u64(columns[14], "scale_field_pow_mul")?,
                parse_u64(columns[15], "scale_group_add")?,
                parse_u64(columns[16], "scale_group_double")?,
                parse_u64(columns[17], "scale_base_points_visited")?,
                parse_u64(columns[18], "scale_cube_table_lookups")?,
            ],
        });
    }
    Ok(rows)
}

fn verify_rows(rows: &[Row], cost_rows: &[CostRow]) -> Result<(), String> {
    let p = 157_u64;
    let r = 151_u64;
    let expected = enumerate_points(p, 1, 4);
    let observed: BTreeSet<Point> = rows.iter().map(|row| row.point).collect();
    if rows.len() != 150 || observed.len() != 150 || observed != expected {
        return Err("complete affine point census mismatch".to_string());
    }
    let mut exact = BTreeSet::new();
    let mut reduced = BTreeSet::new();
    let mut by_point = BTreeMap::new();
    for row in rows {
        if row.counts.iter().sum::<u64>() != 3 * r || row.counts.iter().any(|count| count % 3 != 2)
        {
            return Err("cover-count identity mismatch".to_string());
        }
        let expected_traces = [
            r as i64 - row.counts[0] as i64,
            r as i64 - row.counts[1] as i64,
            r as i64 - row.counts[2] as i64,
        ];
        if row.traces != expected_traces || row.traces.iter().sum::<i64>() != 0 {
            return Err("trace identity mismatch".to_string());
        }
        let e2 = row.traces[0] * row.traces[1]
            + row.traces[1] * row.traces[2]
            + row.traces[2] * row.traces[0];
        let e3 = row.traces[0] * row.traces[1] * row.traces[2];
        if row.e2 != e2 || row.e3 != e3 || e2 % 3 != 0 || e2 > 0 {
            return Err("exact integral invariant mismatch".to_string());
        }
        let expected_feature = ((-e2 / 3).rem_euclid(5) as u8, e3.rem_euclid(5) as u8);
        if row.feature != expected_feature || row.feature.0 >= 5 || row.feature.1 >= 5 {
            return Err("reduced feature mismatch".to_string());
        }
        exact.insert((e2, e3));
        reduced.insert(row.feature);
        by_point.insert(row.point, row.feature);
    }
    let mut pairs = 0_u64;
    let mut distinguished = 0_u64;
    for (&point, &feature) in &by_point {
        let negated = Point {
            x: point.x,
            y: if point.y == 0 { 0 } else { p - point.y },
        };
        if point < negated {
            pairs += 1;
            if by_point.get(&negated).copied() != Some(feature) {
                distinguished += 1;
            }
        }
    }
    if exact.len() != 16 || reduced.len() != 5 || pairs != 75 || distinguished != 0 {
        return Err(format!(
            "structural summary mismatch exact={} reduced={} pairs={} distinguished={}",
            exact.len(),
            reduced.len(),
            pairs,
            distinguished
        ));
    }
    if cost_rows.len() != rows.len() {
        return Err("feature/cost row count mismatch".to_string());
    }
    let mut cost_totals = [0_u64; 16];
    for (row, cost_row) in rows.iter().zip(cost_rows) {
        if row.point != cost_row.point {
            return Err("feature/cost coordinate alignment mismatch".to_string());
        }
        for (total, count) in cost_totals.iter_mut().zip(cost_row.counts) {
            *total = total
                .checked_add(count)
                .ok_or_else(|| "cost total overflow".to_string())?;
        }
    }
    let expected_cost_totals = [
        182_700, 490_050, 23_550, 306_150, 150, 150, 22_500, 67_050, 365_400, 980_100, 47_100,
        612_300, 300, 300, 45_000, 134_100,
    ];
    if cost_totals != expected_cost_totals {
        return Err(format!("cost total mismatch: {cost_totals:?}"));
    }
    println!(
        "h125 structural verifier: refusal confirmed rows={} exact={} reduced={} pairs={} distinguished={} cost_totals={:?}",
        rows.len(),
        exact.len(),
        reduced.len(),
        pairs,
        distinguished,
        cost_totals
    );
    Ok(())
}

fn verify(feature_path: &str, cost_path: &str) -> Result<(), String> {
    let rows = parse_features(feature_path)?;
    let cost_rows = parse_costs(cost_path)?;
    verify_rows(&rows, &cost_rows)
}

fn mutation_selftest(feature_path: &str, cost_path: &str) -> Result<(), String> {
    let rows = parse_features(feature_path)?;
    let cost_rows = parse_costs(cost_path)?;
    verify_rows(&rows, &cost_rows)?;

    let mut failures = 0_u64;

    let mut mutation = rows.clone();
    mutation[0].counts[0] += 3;
    failures += u64::from(verify_rows(&mutation, &cost_rows).is_err());

    let mut mutation = rows.clone();
    mutation[0].e2 += 3;
    failures += u64::from(verify_rows(&mutation, &cost_rows).is_err());

    let mut mutation = rows.clone();
    mutation[0].feature.0 = (mutation[0].feature.0 + 1) % 5;
    failures += u64::from(verify_rows(&mutation, &cost_rows).is_err());

    let mut mutation = rows.clone();
    mutation[1].point = mutation[0].point;
    failures += u64::from(verify_rows(&mutation, &cost_rows).is_err());

    let mut cost_mutation = cost_rows.clone();
    cost_mutation[0].counts[0] += 1;
    failures += u64::from(verify_rows(&rows, &cost_mutation).is_err());

    let mut cost_mutation = cost_rows.clone();
    cost_mutation[0].point = Point { x: 1, y: 1 };
    failures += u64::from(verify_rows(&rows, &cost_mutation).is_err());

    if failures != 6 {
        return Err(format!("mutation refusal mismatch: {failures}/6 refused"));
    }
    println!("h125 structural verifier mutation selftest: pass refused={failures}/6");
    Ok(())
}

fn selftest() -> Result<(), String> {
    let points = enumerate_points(43, 0, 7);
    if points.len() + 1 != 31 || !points.contains(&Point { x: 2, y: 12 }) {
        return Err("curve census fixture failed".to_string());
    }
    println!("h125 structural verifier selftest: pass");
    Ok(())
}

fn run() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    match args.as_slice() {
        [_, flag] if flag == "--selftest" => selftest(),
        [_, flag, features, costs] if flag == "--verify" => verify(features, costs),
        [_, flag, features, costs] if flag == "--mutation-selftest" => {
            mutation_selftest(features, costs)
        }
        _ => Err("usage: h125-structural-verifier --selftest | --verify FEATURES.tsv COSTS.tsv | --mutation-selftest FEATURES.tsv COSTS.tsv".to_string()),
    }
}

fn main() {
    if let Err(error) = run() {
        eprintln!("{error}");
        std::process::exit(1);
    }
}

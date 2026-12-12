//! Construct a relaxed set cover and a total map from the original slots.
//! The integer scores are heuristic inputs, never lower-bound assumptions.
use std::io::{BufWriter, Write};
type M = [u64; 7];
fn has(x: &M, i: usize) -> bool {
    x[i / 64] >> (i % 64) & 1 != 0
}
fn include(x: &mut M, i: usize) {
    x[i / 64] |= 1 << (i % 64);
}
fn main() {
    let dir = std::env::args().nth(1).unwrap();
    let prior = format!("{dir}/top");
    let weights = std::fs::read_to_string("records/scores")
        .unwrap()
        .lines()
        .map(|s| s.parse::<usize>().unwrap())
        .collect::<Vec<_>>();
    let mut mask = vec![[0u64; 7]; 31792];
    let mut load = vec![0; mask.len()];
    let mut pairs = vec![];
    let data = std::fs::read_to_string(format!("{prior}/support-8.tsv")).unwrap();
    assert_eq!(data.lines().count() - 1, weights.len());
    for (i, line) in data.lines().skip(1).enumerate() {
        for s in line.split('\t').nth(2).unwrap().split(';') {
            if let Some((x, y)) = s.split_once(',') {
                pairs.push((i, x.parse::<usize>().unwrap(), y.parse::<usize>().unwrap()));
            } else {
                let x = s.parse::<usize>().unwrap();
                load[x] += weights[i];
                include(&mut mask[x], i);
            }
        }
    }
    // The optional discovery model restricts words. It cannot certify a lower bound.
    let discover = match std::env::args().nth(2).as_deref() {
        None => false,
        Some("--discovery") => true,
        _ => panic!("expected DIR [--discovery]"),
    };
    if discover {
        pairs.clear();
    }
    pairs.sort_by_key(|&(i, x, y)| std::cmp::Reverse((weights[i], load[x].min(load[y]))));
    for (i, x, y) in pairs {
        if has(&mask[x], i) || has(&mask[y], i) {
            continue;
        }
        let j = if load[x] > load[y] { y } else { x };
        load[j] += weights[i];
        include(&mut mask[j], i);
    }
    let sink = |name: &str| BufWriter::new(std::fs::File::create(format!("{dir}/{name}")).unwrap());
    let mut ids = (15504..31792).collect::<Vec<_>>();
    ids.sort_by_cached_key(|&j| {
        std::cmp::Reverse(mask[j].iter().map(|n| n.count_ones()).sum::<u32>())
    });
    let mut cols = Vec::<usize>::new();
    let mut map = sink(if discover {
        "single-map.tsv"
    } else {
        "map.tsv"
    });
    let mut empty = 0;
    let mut comparisons = 0u64;
    for i in ids {
        let v = &mask[i];
        if *v == [0; 7] {
            empty += 1;
        }
        let k = cols
            .iter()
            .copied()
            .find(|&j| {
                comparisons += 1;
                (0..7).all(|a| v[a] & !mask[j][a] == 0)
            })
            .unwrap_or_else(|| {
                cols.push(i);
                i
            });
        writeln!(map, "{i}\t{k}").unwrap();
    }
    let mut f = sink(if discover { "single.lp" } else { "cover.lp" });
    writeln!(
        f,
        "Minimize\n obj: {}",
        cols.iter()
            .map(|j| format!("x{j}"))
            .collect::<Vec<_>>()
            .join(" + ")
    )
    .unwrap();
    writeln!(f, "Subject To").unwrap();
    let mut columns = sink(if discover {
        "single-columns.tsv"
    } else {
        "columns.tsv"
    });
    for &j in &cols {
        let keys = (0..weights.len())
            .filter(|&i| has(&mask[j], i))
            .map(|i| i.to_string())
            .collect::<Vec<_>>();
        writeln!(columns, "{j}\t{}", keys.join(",")).unwrap();
    }
    for i in 0..weights.len() {
        writeln!(
            f,
            " r{i}: {} >= 1",
            cols.iter()
                .filter(|&&j| has(&mask[j], i))
                .map(|j| format!("x{j}"))
                .collect::<Vec<_>>()
                .join(" + ")
        )
        .unwrap();
    }
    if discover {
        writeln!(f, "Binary").unwrap();
        for j in &cols {
            writeln!(f, " x{j}").unwrap();
        }
    }
    writeln!(f, "End").unwrap();
    println!(
        "rows={} empty={empty} comparisons={comparisons} retained={}",
        weights.len(),
        cols.len()
    );
}

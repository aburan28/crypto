//! Assign each ordinary support to one endpoint. Scores affect proof
//! discovery only. The verifier reads the resulting row lists directly.
use std::collections::BTreeSet;
use std::io::{BufWriter, Write};
fn main() {
    let dir = std::env::args().nth(1).unwrap();
    let weights = std::fs::read_to_string("records/scores")
        .unwrap()
        .lines()
        .map(|x| x.parse::<u64>().unwrap())
        .collect::<Vec<_>>();
    let input = std::fs::read_to_string(format!("{dir}/top/support-4.tsv")).unwrap();
    let mut rows = vec![BTreeSet::new(); 2137];
    let mut load = vec![0u64; 31792];
    let mut edges = vec![];
    for (i, line) in input.lines().skip(1).enumerate() {
        if matches!(i, 276 | 933) {
            continue;
        }
        for word in line.split('\t').nth(2).unwrap().split(';') {
            if let Some((a, b)) = word.split_once(',') {
                edges.push((i, a.parse::<usize>().unwrap(), b.parse::<usize>().unwrap()));
            } else {
                let j = word.parse::<usize>().unwrap();
                assert!(rows[i].insert(j));
                load[j] += weights[i];
            }
        }
    }
    edges.sort_by_key(|&(i, x, y)| std::cmp::Reverse((weights[i], load[x].min(load[y]))));
    let mut added = 0;
    for &(i, x, y) in &edges {
        if rows[i].contains(&x) || rows[i].contains(&y) {
            continue;
        }
        let j = if load[x] > load[y] { y } else { x };
        rows[i].insert(j);
        load[j] += weights[i];
        added += 1;
    }
    let mut f = BufWriter::new(std::fs::File::create(format!("{dir}/projection.tsv")).unwrap());
    for (i, row) in rows.iter().enumerate() {
        writeln!(
            f,
            "{}\t{}",
            i + 1,
            row.iter()
                .map(|j| j.to_string())
                .collect::<Vec<_>>()
                .join(",")
        )
        .unwrap();
    }
    f.flush().unwrap();
    println!(
        "PROJECT ordinary_edges={} added={added} incidences={}",
        edges.len(),
        rows.iter().map(|r| r.len()).sum::<usize>()
    );
}

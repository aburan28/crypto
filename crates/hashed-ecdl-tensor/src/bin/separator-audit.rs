//! Separator split audit (Rust).
//!
//! Run with: `cargo run --release --bin separator-audit -- <rows.json>`
//!
//! For each row, parse the exported PACE graph, run the crate's min-fill
//! elimination, replay the order, and record for each bag
//! `(iA, iB, iS, t)`: the interface bits in the eliminated prefix, the
//! remaining suffix, and the bag, plus the bag size.

use hashed_ecdl_tensor::treewidth::{eliminate, Heuristic, PrimalGraph};
use serde_json::Value;
use std::collections::HashSet;
use std::fs;

fn parse_pace(path: &str) -> PrimalGraph {
    let text = fs::read_to_string(path).expect("gr file");
    let mut lines = text
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('c'));
    let header = lines.next().expect("header");
    let mut parts = header.split_whitespace();
    assert_eq!(parts.next(), Some("p"));
    let _ = parts.next();
    let n: usize = parts.next().unwrap().parse().unwrap();
    let _m: usize = parts.next().unwrap().parse().unwrap();
    let mut adjacency = vec![HashSet::new(); n];
    for line in lines {
        let mut it = line.split_whitespace();
        let (Some(u), Some(v)) = (it.next(), it.next()) else {
            continue;
        };
        let u: usize = u.parse().unwrap();
        let v: usize = v.parse().unwrap();
        if u != v {
            adjacency[u - 1].insert((v - 1) as u32);
            adjacency[v - 1].insert((u - 1) as u32);
        }
    }
    PrimalGraph {
        adjacency,
        arities: vec![0; n],
    }
}

fn audit(path: &str, row: &Value) {
    let interface: HashSet<u32> = row["interface"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_u64().unwrap() as u32)
        .collect();
    let b = interface.len();
    let graph = parse_pace(path);
    let n = graph.adjacency.len();
    let elimination = eliminate(&graph, Heuristic::MinFill);
    let mut adj = graph.adjacency.clone();
    let mut alive = vec![true; n];
    let mut prefix_iface = 0usize;
    let mut rows = Vec::new();
    for (step, &v) in elimination.order.iter().enumerate() {
        let v = v as usize;
        let bag: Vec<usize> = adj[v]
            .iter()
            .map(|u| *u as usize)
            .filter(|u| alive[*u])
            .collect();
        let t = bag.len();
        let i_s = bag.iter().filter(|u| interface.contains(&(**u as u32))).count();
        let i_a = prefix_iface;
        let i_b = b - i_a - i_s - usize::from(interface.contains(&(v as u32)));
        let prefix = step;
        let suffix = n - step - 1 - t;
        rows.push((t, i_a, i_b, i_s, prefix, suffix));
        // Fill the bag and eliminate v.
        for i in 0..bag.len() {
            for j in (i + 1)..bag.len() {
                let (a, c) = (bag[i], bag[j]);
                adj[a].insert(c as u32);
                adj[c].insert(a as u32);
            }
        }
        for u in &bag {
            adj[*u].remove(&(v as u32));
        }
        adj[v].clear();
        alive[v] = false;
        if interface.contains(&(v as u32)) {
            prefix_iface += 1;
        }
    }
    let balanced: Vec<_> = rows
        .iter()
        .filter(|r| r.4.min(r.5) >= n / 4)
        .collect();
    let min_bal = balanced.iter().min_by_key(|r| r.0);
    let valid: Vec<_> = balanced
        .iter()
        .filter(|r| r.1 > 0 && r.2 > 0 && r.3 == 0)
        .collect();
    let max_t = rows.iter().map(|r| r.0).max().unwrap_or(0);
    println!(
        "== {} b={} n={} B={} balanced={} valid={}",
        row["relation"].as_str().unwrap_or("?"),
        row["bits"].as_u64().unwrap_or(0),
        n,
        b,
        balanced.len(),
        valid.len()
    );
    if let Some(r) = min_bal {
        println!(
            "  min balanced t={} (iA={} iB={} iS={} prefix={} suffix={})",
            r.0, r.1, r.2, r.3, r.4, r.5
        );
    }
    if let Some(r) = balanced.iter().max_by_key(|r| r.3) {
        println!("  max iS balanced: t={} iS={}", r.0, r.3);
    }
    let low = balanced.iter().filter(|r| r.0 < b / 2).count();
    println!("  balanced bags with t < B/2 = {}: {}", b / 2, low);
    if let Some(r) = valid.iter().min_by_key(|r| r.0) {
        println!(
            "  min valid t={} (iA={} iB={} iS={}); max(iA,iB)={}",
            r.0,
            r.1,
            r.2,
            r.3,
            r.1.max(r.2)
        );
    }
    println!("  global max t={}", max_t);
}

fn main() {
    let path = std::env::args().nth(1).expect("rows.json");
    let rows: Value = serde_json::from_str(&fs::read_to_string(path).unwrap()).unwrap();
    for row in rows.as_array().unwrap() {
        let gr = row["gr_file"].as_str().unwrap();
        if fs::metadata(gr).is_ok() {
            audit(gr, row);
        } else {
            println!("== {}: missing {}", row["relation"], gr);
        }
    }
}

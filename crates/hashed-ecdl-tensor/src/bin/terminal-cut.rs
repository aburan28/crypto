//! Gate-level terminal cut for the encoder graphs (Rust).
//!
//! Run with: `cargo run --release --bin terminal-cut -- <rows.json>`
//!
//! Contract the operand terminal bits (A = first half of the interface,
//! B = second half plus the output vertex) into a source/sink, make every
//! gate vertex capacity 1, and compute the minimum vertex cut through gates.
//! This is the optimal lopsided separator between the operands; it is a graph
//! measurement, not a treewidth bound.

use serde_json::Value;
use std::collections::VecDeque;
use std::fs;

const INF: i64 = 1 << 40;

struct Dinic {
    to: Vec<usize>,
    cap: Vec<i64>,
    adj: Vec<Vec<usize>>,
    level: Vec<i32>,
    iter: Vec<usize>,
}

impl Dinic {
    fn new(n: usize) -> Self {
        Self {
            to: vec![],
            cap: vec![],
            adj: vec![vec![]; n],
            level: vec![],
            iter: vec![],
        }
    }
    fn add(&mut self, u: usize, v: usize, c: i64) {
        self.adj[u].push(self.to.len());
        self.to.push(v);
        self.cap.push(c);
        self.adj[v].push(self.to.len());
        self.to.push(u);
        self.cap.push(0);
    }
    fn bfs(&mut self, s: usize, t: usize) -> bool {
        self.level = vec![-1; self.adj.len()];
        let mut q = VecDeque::new();
        self.level[s] = 0;
        q.push_back(s);
        while let Some(u) = q.pop_front() {
            for &e in &self.adj[u] {
                if self.cap[e] > 0 && self.level[self.to[e]] < 0 {
                    self.level[self.to[e]] = self.level[u] + 1;
                    q.push_back(self.to[e]);
                }
            }
        }
        self.level[t] >= 0
    }
    fn dfs(&mut self, u: usize, t: usize, f: i64) -> i64 {
        if u == t {
            return f;
        }
        while self.iter[u] < self.adj[u].len() {
            let e = self.adj[u][self.iter[u]];
            let v = self.to[e];
            if self.cap[e] > 0 && self.level[v] == self.level[u] + 1 {
                let d = self.dfs(v, t, f.min(self.cap[e]));
                if d > 0 {
                    self.cap[e] -= d;
                    self.cap[e ^ 1] += d;
                    return d;
                }
            }
            self.iter[u] += 1;
        }
        0
    }
    fn maxflow(&mut self, s: usize, t: usize) -> i64 {
        let mut flow = 0;
        while self.bfs(s, t) {
            self.iter = vec![0; self.adj.len()];
            loop {
                let f = self.dfs(s, t, INF);
                if f == 0 {
                    break;
                }
                flow += f;
            }
        }
        flow
    }
}

fn parse_pace(path: &str) -> Vec<Vec<usize>> {
    let text = fs::read_to_string(path).expect("gr");
    let mut lines = text
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('c'));
    let header = lines.next().unwrap();
    let mut parts = header.split_whitespace();
    assert_eq!(parts.next(), Some("p"));
    let _ = parts.next();
    let n: usize = parts.next().unwrap().parse().unwrap();
    let mut adj = vec![vec![]; n];
    for line in lines {
        let mut it = line.split_whitespace();
        let (Some(u), Some(v)) = (it.next(), it.next()) else {
            continue;
        };
        let u: usize = u.parse().unwrap();
        let v: usize = v.parse().unwrap();
        if u != v {
            adj[u - 1].push(v - 1);
            adj[v - 1].push(u - 1);
        }
    }
    adj
}

fn cut(path: &str, row: &Value) {
    let adj = parse_pace(path);
    let n = adj.len();
    let interface: Vec<usize> = row["interface"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_u64().unwrap() as usize)
        .collect();
    let half = interface.len() / 2;
    let a_set: std::collections::HashSet<usize> = interface[..half].iter().copied().collect();
    let mut b_set: std::collections::HashSet<usize> = interface[half..].iter().copied().collect();
    // The output/check gate is the last vertex in the encoder's PACE export.
    b_set.insert(n - 1);
    // Node ids: gates 0..n (in/out), source n, sink n+1.
    let nodes = 2 * n + 2;
    let src = 2 * n;
    let snk = 2 * n + 1;
    let mut din = Dinic::new(nodes);
    for v in 0..n {
        if a_set.contains(&v) || b_set.contains(&v) {
            continue; // contracted terminals, uncuttable
        }
        din.add(2 * v, 2 * v + 1, 1);
    }
    let is_a = |v: usize| a_set.contains(&v);
    let is_b = |v: usize| b_set.contains(&v);
    for u in 0..n {
        for &v in &adj[u] {
            if u >= v {
                continue;
            }
            // Classify the undirected edge; add only directions that can lie
            // on a source-to-sink path.
            match (is_a(u), is_b(u), is_a(v), is_b(v)) {
                (true, _, true, _) | (false, true, false, true) => {}
                (true, _, false, true) => {
                    // Direct A-B edge: a finite gate cut does not exist.
                }
                (true, _, false, false) => din.add(src, 2 * v, INF),
                (false, false, true, _) => din.add(src, 2 * u, INF),
                (false, true, false, false) => din.add(2 * v + 1, snk, INF),
                (false, false, false, true) => din.add(2 * u + 1, snk, INF),
                (false, false, false, false) => {
                    din.add(2 * u + 1, 2 * v, INF);
                    din.add(2 * v + 1, 2 * u, INF);
                }
                _ => {}
            }
        }
    }
    let flow = din.maxflow(src, snk);
    println!(
        "== {} b={} n={} A={} B={} min_gate_terminal_cut={}",
        row["relation"].as_str().unwrap_or("?"),
        row["bits"].as_u64().unwrap_or(0),
        n,
        a_set.len(),
        b_set.len(),
        flow
    );
}

fn main() {
    let path = std::env::args().nth(1).expect("rows.json");
    let rows: Value = serde_json::from_str(&fs::read_to_string(path).unwrap()).unwrap();
    for row in rows.as_array().unwrap() {
        if let Some(gr) = row["gr_file"].as_str() {
            if fs::metadata(gr).is_ok() {
                cut(gr, row);
            }
        }
    }
}

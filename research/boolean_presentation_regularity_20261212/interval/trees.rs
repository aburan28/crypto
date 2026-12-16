//! Direct enumeration at small orders and a separate tree recurrence.
use std::collections::BTreeMap;

type Edge = (usize, usize);
const A: [Edge; 8] = [
    (0, 5),
    (0, 7),
    (0, 8),
    (1, 4),
    (1, 6),
    (2, 4),
    (2, 5),
    (3, 4),
];
const B: [Edge; 8] = [
    (0, 4),
    (0, 5),
    (0, 8),
    (1, 5),
    (1, 7),
    (2, 5),
    (2, 6),
    (3, 4),
];

fn degrees(n: usize, edges: &[Edge]) -> Vec<usize> {
    let mut d = vec![0; n];
    for &(u, v) in edges {
        d[u] += 1;
        d[v] += 1;
    }
    d
}

fn sides(deg: &[usize], color: impl Fn(usize) -> bool) -> [Vec<usize>; 2] {
    let mut profile = [vec![], vec![]];
    for (v, &d) in deg.iter().enumerate() {
        profile[color(v) as usize].push(d);
    }
    for side in &mut profile {
        side.sort_unstable();
    }
    profile.sort();
    profile
}

// Minimum degree sum for every independent set size, by vertex subsets.
fn direct(n: usize, edges: &[Edge]) -> Vec<usize> {
    let mut best = vec![usize::MAX; n + 1];
    for set in 0usize..1 << n {
        let mut cost = 0;
        let mut legal = true;
        for &(u, v) in edges {
            let hits = ((set >> u) & 1) + ((set >> v) & 1);
            if hits == 2 {
                legal = false;
                break;
            }
            cost += hits;
        }
        if legal {
            let j = set.count_ones() as usize;
            best[j] = best[j].min(cost);
        }
    }
    best.truncate(best.iter().position(|&x| x == usize::MAX).unwrap_or(n + 1));
    best
}

#[test]
fn first_distinction_at_nine() {
    for (n, expected) in (2..=8).zip([1, 1, 5, 13, 114, 513, 6314]) {
        let mut found = BTreeMap::new();
        let mut count = 0;
        for a in 1..=n / 2 {
            let pairs: Vec<Edge> = (0..a).flat_map(|i| (a..n).map(move |j| (i, j))).collect();
            for mask in 0usize..1 << pairs.len() {
                if mask.count_ones() as usize != n - 1 {
                    continue;
                }
                let g: Vec<Edge> = pairs
                    .iter()
                    .enumerate()
                    .filter(|(j, _)| mask & (1 << j) != 0)
                    .map(|(_, &e)| e)
                    .collect();
                let mut reach = 1usize;
                loop {
                    let old = reach;
                    for &(u, v) in &g {
                        let e = (1 << u) | (1 << v);
                        if e & reach != 0 {
                            reach |= e;
                        }
                    }
                    if reach == old {
                        break;
                    }
                }
                if reach != (1 << n) - 1 {
                    continue;
                }
                count += 1;
                let cost = direct(n, &g);
                // For a bipartite graph, maximum matching size = n - alpha.
                let matching = n + 1 - cost.len();
                let key = (sides(&degrees(n, &g), |v| v < a), matching);
                if let Some(prev) = found.insert(key, cost.clone()) {
                    assert_eq!(prev, cost);
                }
            }
        }
        println!("n={n}, spanning trees with fixed color classes={count}");
        assert_eq!(count, expected);
    }
    assert_eq!(direct(9, &A), [0, 1, 2, 3, 4, 6]);
    assert_eq!(direct(9, &B), [0, 1, 2, 3, 4, 7]);
}

fn chain(block: &[Edge], r: usize) -> Vec<Edge> {
    let mut edges = vec![];
    for i in 0..r {
        let start = 9 * i;
        if i > 0 {
            edges.push((start - 9 + 2, start + 1));
        }
        edges.extend(block.iter().map(|&(u, v)| (start + u, start + v)));
    }
    edges
}

// Store minimum total degree by cardinality, conditional on selecting
// or excluding the root. No block boundaries enter this recurrence.
fn tree_cost(n: usize, edges: &[Edge]) -> Vec<usize> {
    fn best(mut a: Vec<usize>, b: Vec<usize>) -> Vec<usize> {
        a.resize(a.len().max(b.len()), usize::MAX);
        for (x, y) in a.iter_mut().zip(b) {
            *x = (*x).min(y);
        }
        a
    }
    fn combine(a: &[usize], b: &[usize]) -> Vec<usize> {
        let mut out = vec![usize::MAX; a.len() + b.len() - 1];
        for (i, &x) in a.iter().enumerate() {
            for (j, &y) in b.iter().enumerate() {
                out[i + j] = out[i + j].min(x.saturating_add(y));
            }
        }
        out
    }
    fn visit(
        g: &[Vec<usize>],
        v: usize,
        parent: usize,
        seen: &mut [bool],
    ) -> (Vec<usize>, Vec<usize>) {
        assert!(!seen[v]);
        seen[v] = true;
        let mut no = vec![0];
        let mut yes = vec![usize::MAX, g[v].len()];
        for &w in &g[v] {
            if w == parent {
                continue;
            }
            let (a, b) = visit(g, w, v, seen);
            yes = combine(&yes, &a);
            no = combine(&no, &best(a, b));
        }
        (no, yes)
    }
    let mut g = vec![vec![]; n];
    for &(u, v) in edges {
        g[u].push(v);
        g[v].push(u);
    }
    let mut seen = vec![false; n];
    let (a, b) = visit(&g, 0, n, &mut seen);
    assert!(seen.into_iter().all(|x| x));
    best(a, b)
}

#[test]
fn chains_through_forty_blocks() {
    let color = |v: usize| (v % 9 < 4) ^ (v / 9 % 2 == 1);
    for r in 1usize..=40 {
        let n = 9 * r;
        let first = chain(&A, r);
        let second = chain(&B, r);
        assert_eq!(
            sides(&degrees(n, &first), color),
            sides(&degrees(n, &second), color)
        );
        for (edges, step) in [(&first, 2), (&second, 3)] {
            assert_eq!(edges.len(), n - 1);
            assert!(edges.iter().all(|&(u, v)| color(u) != color(v)));
            assert_eq!(degrees(n, edges).into_iter().max(), Some(3));
            let cost = tree_cost(n, edges);
            let expected: Vec<_> = (0..=5 * r)
                .map(|j| j.min(4 * r) + step * j.saturating_sub(4 * r))
                .collect();
            assert_eq!(cost, expected, "r={r}, step={step}");
        }
    }
}

//! Exact endpoint counts in the 22-zero boundary subsystem.
use super::{num, read, Row, END};
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::io::Write;
const FULL: usize = 4095;
type Graph = Vec<Vec<(usize, usize)>>;

// Start at the least vertex of a prospective cycle. A walk cannot
// repeat a label, so this search has depth at most 13.
fn walk(start: usize, v: usize, mask: usize, adj: &Graph) -> usize {
    let mut n = 1;
    for &(w, bit) in &adj[v] {
        if mask & bit != 0 || w < start {
            continue;
        }
        assert_ne!(w, start, "cycle with distinct labels");
        n += walk(start, w, mask | bit, adj);
    }
    n
}

type Tree = BTreeMap<usize, Vec<usize>>;
fn trees(adj: &Graph) -> (Vec<Tree>, Tree, usize) {
    let mut at = vec![Tree::new(); END];
    let mut any = Tree::new();
    let mut queue = VecDeque::new();
    for (u, e) in adj.iter().enumerate() {
        if !e.is_empty() {
            at[u].insert(0, vec![u]);
            queue.push_back((u, 0));
        }
    }
    let mut visits = 0;
    while let Some((u, m)) = queue.pop_front() {
        visits += 1;
        for &(v, edge) in &adj[u] {
            if edge > FULL || m & edge != 0 {
                continue;
            }
            // Joining disjoint label sets across this edge gives a tree. The
            // two parts cannot meet elsewhere by the cycle check. Hence one
            // representative per root and mask suffices, independent of its shape.
            let candidates = at[v]
                .keys()
                .copied()
                .filter(|r| r & (m | edge) == 0)
                .collect::<Vec<_>>();
            for r in candidates {
                let union = m | edge | r;
                if at[u].contains_key(&union) && at[v].contains_key(&union) {
                    continue;
                }
                let mut endpoints = at[u][&m].clone();
                endpoints.extend_from_slice(&at[v][&r]);
                any.entry(union).or_insert_with(|| endpoints.clone());
                for w in [u, v] {
                    if let std::collections::btree_map::Entry::Vacant(e) = at[w].entry(union) {
                        e.insert(endpoints.clone());
                        queue.push_back((w, union));
                    }
                }
            }
        }
    }
    (at, any, visits)
}
fn partitions(any: &Tree) -> Vec<Vec<usize>> {
    // The cheapest partition of a set of labels into connected sets.
    // Each component needs one more vertex than its edge count.
    let mut best = vec![vec![]; FULL + 1];
    for m in 1..=FULL {
        let mut p = m;
        while p != 0 {
            if any.contains_key(&p) && (best[m].is_empty() || best[m ^ p].len() + 1 < best[m].len())
            {
                best[m] = best[m ^ p].clone();
                best[m].push(p);
            }
            p = (p - 1) & m;
        }
        assert!(!best[m].is_empty());
    }
    best
}
fn forced(a: usize, b: usize, at: &[Tree], parts: &[Vec<usize>]) -> Vec<(usize, usize, usize)> {
    // The component containing the forced edge splits at that edge
    // into one tree rooted at each endpoint, either of which can be trivial.
    let mut tab = vec![(usize::MAX, 0, 0); FULL + 1];
    for &x in at[a].keys() {
        for &y in at[b].keys() {
            if x & y != 0 {
                continue;
            }
            let mut rest = FULL ^ (x | y);
            loop {
                let m = x | y | rest;
                let cost = 2 + m.count_ones() as usize + parts[rest].len();
                tab[m] = tab[m].min((cost, x, y));
                if rest == 0 {
                    break;
                }
                rest = (rest - 1) & (FULL ^ (x | y));
            }
        }
    }
    tab
}
pub(super) fn check(
    d: &str,
    rows: &[Row],
    mixed: &BTreeSet<usize>,
    active: &BTreeSet<usize>,
    zero: &[bool],
) {
    let mut g = vec![0usize; END];
    for l in read(format!("{d}/top/pool-4.tsv")).lines().skip(1) {
        let (j, v) = l.split_once('\t').unwrap();
        g[num(j)] = v
            .split(',')
            .nth(8)
            .unwrap()
            .parse::<i32>()
            .unwrap()
            .unsigned_abs() as usize;
    }
    let mut pure = vec![];
    let mut required = vec![276, 933];
    for (i, r) in rows.iter().enumerate() {
        let kinds = r
            .iter()
            .filter(|(a, b)| a == b)
            .fold(0, |m, &(j, _)| m | 1 << g[j]);
        if kinds == 2 {
            pure.push(i);
        }
        if kinds == 2 || kinds == 6 {
            required.push(i);
        }
    }
    assert_eq!(required.len(), 38);
    pure.sort_by_key(|&i| &rows[i]);
    pure.dedup_by_key(|i| &rows[*i]);
    assert_eq!(pure.len(), 12);
    let mut adj = vec![vec![]; END];
    let mut masks = BTreeMap::new();
    let mut edges = 0;
    let mut connect = |a: usize, b: usize, bit: usize| {
        adj[a].push((b, bit));
        adj[b].push((a, bit));
    };
    for (k, &i) in pure.iter().enumerate() {
        for &(a, b) in &rows[i] {
            if a == b {
                assert!(!active.contains(&a));
                if !mixed.contains(&a) {
                    *masks.entry(a).or_insert(0usize) |= 1 << k;
                }
            } else if zero[a] && zero[b] {
                connect(a, b, 1 << k);
                edges += 1;
            } else {
                assert!([a, b]
                    .iter()
                    .any(|j| mixed.contains(j) && !active.contains(j)));
            }
        }
    }
    assert_eq!((masks.len(), edges), (374, 1432));
    let mut options = [vec![(0, vec![])], vec![], vec![]];
    for (&a, &m) in &masks {
        options[1].push((m, vec![a]));
        for (&b, &n) in masks.range(..a) {
            options[2].push((m | n, vec![a, b]));
        }
    }
    for row in &mut options {
        row.sort();
        row.dedup_by_key(|x| x.0);
    }
    let mut pairs = vec![];
    for (q, &(a, b)) in rows[276].iter().enumerate() {
        if zero[a] && zero[b] {
            pairs.push((q, a, b));
            connect(a, b, 1 << 12);
        }
    }
    assert_eq!(pairs.len(), 96);
    let walks = (0..END)
        .filter(|&u| !adj[u].is_empty())
        .map(|u| walk(u, u, 0, &adj))
        .sum::<usize>();
    let (at, any, visits) = trees(&adj);
    let parts = partitions(&any);
    let mut base = BTreeSet::new();
    for half in ["0", "1"] {
        let data = read(format!("{d}/mixed-pairs.tsv"));
        let line = data
            .lines()
            .find(|l| l.split('\t').next() == Some(half))
            .unwrap();
        base.extend(line.split('\t').skip(1).take(2).map(num));
    }
    assert_eq!(base.len(), 4);
    super::thirds::check(d, rows, zero, &pure, &required, &base, &masks);
    let mut hist = BTreeMap::new();
    let mut file = std::fs::File::create(format!("{d}/forest.tsv")).unwrap();
    writeln!(file, "index0\tsingletons\tzeros\tclasses").unwrap();
    for (q, a, b) in pairs {
        let tab = forced(a, b, &at, &parts);
        let mut minima = [0usize; 3];
        for (s, list) in options.iter().enumerate() {
            let (mask, chosen) = list.iter().min_by_key(|(m, _)| tab[FULL ^ *m].0).unwrap();
            let (n, x, y) = tab[FULL ^ mask];
            let mut slots = base.clone();
            slots.extend(chosen);
            slots.extend(&at[a][&x]);
            slots.extend(&at[b][&y]);
            for component in &parts[FULL ^ mask ^ x ^ y] {
                slots.extend(&any[component]);
            }
            assert_eq!(slots.len(), 4 + s + n);
            assert_eq!(slots.iter().filter(|&&j| zero[j]).count(), n);
            assert!(slots.contains(&a) && slots.contains(&b));
            for &i in &required {
                assert!(rows[i]
                    .iter()
                    .any(|(u, v)| slots.contains(u) && slots.contains(v)));
            }
            minima[s] = n;
            let ids = slots
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(",");
            writeln!(file, "{q}\t{s}\t{n}\t{ids}").unwrap();
        }
        *hist.entry(minima).or_insert(0usize) += 1;
    }
    println!("FOREST edges={edges} forced=96 walks={walks} rooted={visits} connected={} constructions=288 minima={hist:?}",any.len());
}

#[cfg(test)]
mod tests {
    use super::*;
    fn triangle(last: usize) -> Graph {
        let mut adj = vec![vec![]; 3];
        for (a, b, e) in [(0, 1, 1), (1, 2, 2), (2, 0, last)] {
            adj[a].push((b, e));
            adj[b].push((a, e));
        }
        adj
    }
    #[test]
    #[should_panic(expected = "cycle with distinct labels")]
    fn reject_cycle() {
        walk(0, 0, 0, &triangle(4));
    }
    #[test]
    fn repeated_label() {
        let adj = triangle(1);
        walk(0, 0, 0, &adj);
        let (_, all, _) = trees(&adj);
        assert_eq!(all[&3].len(), 3);
    }
}

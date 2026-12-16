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

// The two kinds of half in SEPARATION.md. Return two vertices avoided by
// the displayed independent set, for the join and the optional path.
fn half(h: usize, spine: bool) -> (Vec<Edge>, [usize; 2]) {
    let mut g = Vec::new();
    let mut ports = Vec::new();
    if spine {
        let mut next = 3 * h + 1;
        for i in 0..3 * h {
            if i >= 2 * h + 1 {
                g.push((i, i + 1));
                continue;
            }
            g.push((i, next));
            if i < h + 2 {
                g.push((next, next + 1));
                ports.push(next + 1);
                next += 1;
            }
            g.push((next, i + 1));
            next += 1;
        }
        for v in (0..=3 * h).chain([0, 3 * h]) {
            g.push((v, next));
            next += 1;
        }
    } else {
        let centers = 2 * h + 1;
        for i in 0..h {
            for v in 2 * i..=2 * i + 2 {
                g.push((centers + i, v));
            }
        }
        let deg = degrees(centers + h, &g);
        let mut next = centers + h;
        for (v, &d) in deg.iter().enumerate().take(centers) {
            for _ in d..3 {
                g.push((v, next));
                g.push((next, next + 1));
                ports.push(next);
                next += 2;
            }
        }
    }
    assert_eq!(g.len(), 9 * h + 6);
    (g, [ports[0], ports[1]])
}

fn doubled(h: usize, spine: bool, t: usize) -> Vec<Edge> {
    let (mut g, [join, mut last]) = half(h, spine);
    let half_n = g.len() + 1;
    let copy: Vec<_> = g.iter().map(|&(u, v)| (u + half_n, v + half_n)).collect();
    g.extend(copy);
    g.push((join, join + half_n));
    for v in 2 * half_n..2 * half_n + t {
        g.push((last, v));
        last = v;
    }
    g
}

fn profile(n: usize, g: &[Edge]) -> [Vec<usize>; 2] {
    let mut adj = vec![vec![]; n];
    for &(u, v) in g {
        adj[u].push(v);
        adj[v].push(u);
    }
    let mut colors = vec![None; n];
    let mut pending = vec![(0, false)];
    while let Some((v, side)) = pending.pop() {
        if let Some(old) = colors[v] {
            assert_eq!(old, side);
            continue;
        }
        colors[v] = Some(side);
        pending.extend(adj[v].iter().map(|&w| (w, !side)));
    }
    let deg = degrees(n, g);
    assert!(deg.iter().all(|&d| (1..=3).contains(&d)));
    sides(&deg, |v| colors[v].unwrap())
}

#[test]
fn doubled_trees_with_every_padding_length() {
    for h in 1usize..=12 {
        let b = 2 * h + 1;
        let leaves = 2 * (3 * h + 3);
        for t in 0usize..18 {
            let n = 18 * h + 14 + t;
            let p = t.div_ceil(2);
            let k = leaves + 4 * b + (2 * p).saturating_sub(1);
            let a = doubled(h, true, t);
            let z = doubled(h, false, t);
            assert_eq!(profile(n, &a), profile(n, &z));
            let ca = tree_cost(n, &a);
            let cz = tree_cost(n, &z);
            assert_eq!(ca.len(), leaves + 2 * b + p + 1);
            assert_eq!(ca.len(), cz.len());
            let high = |c: &[usize]| c.iter().rposition(|&x| x <= k).unwrap();
            assert_eq!(high(&ca), leaves + 2 * b + p);
            assert_eq!(high(&cz), leaves + 4 * b / 3 + p);
            let gap = high(&ca) - high(&cz);
            assert_eq!(gap, (2 * b).div_ceil(3));
            if t == 0 {
                assert_eq!(gap, (2 * n + 13) / 27);
            }
            for budget in 0..n {
                let get = |c: &[usize]| c.partition_point(|&x| x <= budget) - 1;
                assert!(get(&ca).abs_diff(get(&cz)) <= (2 * n + 13) / 27);
            }
        }
    }
}

// Root at a leaf. Every other vertex of a subcubic tree then has at most
// two children. Store one representative per unordered pair of children.
#[test]
fn compare_all_shapes_through_fourteen() {
    let mut rooted: Vec<Vec<Vec<Edge>>> = vec![vec![], vec![vec![]]];
    for order in 2usize..=13 {
        let mut list = Vec::new();
        for l in 0..=(order - 1) / 2 {
            let r = order - 1 - l;
            for (j, right) in rooted[r].iter().enumerate() {
                let mut base = right.clone();
                base.push((order - 1, r - 1));
                if l == 0 {
                    list.push(base);
                    continue;
                }
                for (i, left) in rooted[l].iter().enumerate() {
                    if l == r && i > j {
                        break;
                    }
                    let mut tree = base.clone();
                    tree.extend(left.iter().map(|&(u, v)| (u + r, v + r)));
                    tree.push((order - 1, r + l - 1));
                    list.push(tree);
                }
            }
        }
        rooted.push(list);
    }
    let mut counts = Vec::new();
    for n in 2usize..=14 {
        let mut ranges = BTreeMap::new();
        for tree in &rooted[n - 1] {
            let mut g = tree.clone();
            g.push((n - 1, n - 2));
            let cost = tree_cost(n, &g);
            if n <= 9 {
                assert_eq!(cost, direct(n, &g));
            }
            let key = (profile(n, &g), n + 1 - cost.len());
            let entry = ranges.entry(key).or_insert_with(|| vec![(n, 0); n]);
            for (k, (lo, hi)) in entry.iter_mut().enumerate() {
                let high = cost.partition_point(|&x| x <= k) - 1;
                *lo = (*lo).min(high);
                *hi = (*hi).max(high);
            }
        }
        let gap = ranges
            .values()
            .flatten()
            .map(|(lo, hi)| hi - lo)
            .max()
            .unwrap();
        assert!(gap <= (2 * n + 13) / 27);
        counts.push(gap);
        println!(
            "n={n}, leaf-rooted representatives={}, maximum gap={gap}",
            rooted[n - 1].len()
        );
    }
    assert_eq!(counts, [0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1]);
}

#[test]
fn two_units_at_order_twenty_two() {
    fn pair(mut edges: Vec<Edge>) -> Vec<Edge> {
        let copy: Vec<_> = edges.iter().map(|&(u, v)| (u + 11, v + 11)).collect();
        edges.extend(copy);
        edges.push((0, 11));
        edges
    }
    let a = pair(
        (0..6)
            .map(|i| (i, i + 1))
            .chain([(0, 7), (3, 8), (6, 9), (6, 10)])
            .collect(),
    );
    let b = pair(vec![
        (0, 1),
        (0, 2),
        (1, 3),
        (3, 4),
        (1, 5),
        (5, 6),
        (2, 7),
        (7, 8),
        (2, 9),
        (9, 10),
    ]);
    let side = vec![1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3];
    for (tree, expected) in [(&a, 12), (&b, 10)] {
        assert_eq!(profile(22, tree), [side.clone(), side.clone()]);
        let cost = tree_cost(22, tree);
        assert_eq!(cost.len(), 13);
        assert_eq!(cost.partition_point(|&x| x <= 16) - 1, expected);
    }
}

// Finite extremizers from EXACT.md. Both constructors return an attachment
// vertex of degree two. The B constructor returns both possible colors.
fn hub_tree(b: usize) -> (Vec<Edge>, [usize; 2]) {
    let left = if b % 2 == 0 { 2 * (b / 4) } else { b / 2 };
    let mut graph = vec![];
    let mut start = 0;
    let mut join = vec![];
    let mut spare = vec![];
    for c in [left, b - left] {
        let u = c.div_ceil(2);
        join.push(start);
        let mut next = start + u;
        let mut centers = Vec::new();
        for i in start..start + u - 1 {
            graph.extend([(i, next), (next, i + 1)]);
            centers.push(next);
            next += 1;
        }
        // Reserve a port for the join on the first hub. Put the
        // optional extra leaf on the last hub.
        for i in 0..u {
            let count = if i + 1 == u { 2 } else { 1 };
            for j in 0..count {
                graph.push((start + i, next));
                if !(c % 2 == 1 && i + 1 == u && j == 1) {
                    centers.push(next);
                }
                next += 1;
            }
        }
        assert_eq!(centers.len(), c);
        let deg = degrees(next, &graph);
        spare.push(next);
        for v in centers {
            for _ in deg[v]..3 {
                graph.extend([(v, next), (next, next + 1)]);
                next += 2;
            }
        }
        start = next;
    }
    graph.push((join[0], join[1]));
    (graph, [spare[0], spare[1]])
}

fn signed_tree(b: usize) -> (Vec<Edge>, usize) {
    let u = b.div_ceil(2);
    let singles = u - 2;
    let mut core = Vec::new();
    let mut signs = vec![b % 4 == 2];
    let mut arm = |changes: usize, extra_plus: usize, extra_minus: usize| {
        let mut last = 0;
        let mut plus = extra_plus;
        let mut minus = extra_minus;
        for i in 0..=changes {
            let sign = signs[0] ^ (i % 2 == 1);
            let extra = if sign {
                std::mem::take(&mut plus)
            } else {
                std::mem::take(&mut minus)
            };
            for _ in 0..extra + usize::from(i != 0) {
                core.push((last, signs.len()));
                last = signs.len();
                signs.push(sign);
            }
        }
    };
    if b % 4 == 2 {
        let extra = (singles - 3) / 2;
        arm(1, 1, 0);
        arm(1, 1, 0);
        arm(b - 1, 1 + extra, extra);
    } else {
        let plus = if b % 2 == 0 {
            singles / 2
        } else {
            (singles + 1 + usize::from(b % 4 == 3)) / 2
        };
        arm(b + 1, plus, singles - plus);
    }
    assert_eq!(signs.len(), b + u);
    let mut graph = Vec::new();
    let mut next = signs.len();
    let mut doubles = b - singles;
    let mut spare = None;
    for (v, d) in degrees(next, &core).into_iter().enumerate() {
        for _ in d..3 {
            graph.push((v, next));
            next += 1;
        }
    }
    for (i, j) in core {
        if signs[i] == signs[j] {
            graph.extend([(i, next), (next, j)]);
            next += 1;
        } else if doubles > 0 {
            graph.extend([(i, next), (next, next + 1), (next + 1, j)]);
            spare = Some(next);
            next += 2;
            doubles -= 1;
        } else {
            graph.push((i, j));
        }
    }
    assert_eq!(doubles, 0);
    (graph, spare.unwrap())
}

fn extend_at(g: &[Edge], mut last: usize, t: usize) -> Vec<Edge> {
    let mut out = g.to_vec();
    for v in g.len() + 1..=g.len() + t {
        out.push((last, v));
        last = v;
    }
    out
}

#[test]
fn exact_gap_at_each_order_through_360() {
    let mut residues = [0; 4];
    for n in 9usize..=360 {
        let gap = (2 * n + 10) / 27;
        let b = 3 * gap - 2;
        let initial = (9 * b + 8).div_ceil(2);
        let t = n - initial;
        let p = t.div_ceil(2);
        let ((left, port), (right, options)) = if gap == 1 {
            ((A.to_vec(), 1), (B.to_vec(), [1, 2]))
        } else {
            residues[b % 4] += 1;
            (signed_tree(b), hub_tree(b))
        };
        assert_eq!(left.len() + 1, initial);
        assert_eq!(right.len() + 1, initial);
        assert_eq!(profile(initial, &left), profile(initial, &right));
        let leaves = degrees(initial, &left)
            .into_iter()
            .filter(|&d| d == 1)
            .count();
        let a = extend_at(&left, port, t);
        let want = profile(n, &a);
        let z = options
            .into_iter()
            .map(|w| extend_at(&right, w, t))
            .find(|g| profile(n, g) == want)
            .expect("no matching attachment color");
        let k = leaves + 2 * b + (2 * p).saturating_sub(1);
        let ca = tree_cost(n, &a);
        let cz = tree_cost(n, &z);
        assert_eq!(ca.len(), leaves + b + p + 1);
        assert_eq!(cz.len(), ca.len());
        let high = |cost: &[usize], budget| cost.partition_point(|&x| x <= budget) - 1;
        assert_eq!(high(&ca, k), leaves + b + p);
        assert_eq!(high(&cz, k), leaves + b + p - gap);
        for budget in 0..n {
            assert!(
                high(&ca, budget).abs_diff(high(&cz, budget)) <= gap,
                "n={n} k={budget}"
            );
        }
    }
    assert!(residues.iter().all(|&count| count > 0));
    println!("orders 9 through 360, cases by residue for orders at least 22 = {residues:?}");
}

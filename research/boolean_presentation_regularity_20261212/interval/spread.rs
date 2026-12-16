//! Exhaustive checks for the graph interval and the extremal spread.
//! Edges have a stable order. Two bits per edge encode retained incidences.
type Edge = (usize, usize);

fn cap(m: usize, k: usize) -> usize {
    k.min(2 * m - k).min(m.saturating_sub(1))
}

// Choose the vertex variables. Every edge variable that remains legal can
// then be included. This computes the degree from the forbidden pairs,
// without using the uncovered-vertex formula or either endpoint formula.
fn ranges(n: usize, edges: &[Edge]) -> Vec<(usize, usize)> {
    let m = edges.len();
    let mut choices = Vec::new();
    for vertices in 0_usize..1 << n {
        let mut incidences = 0_usize;
        let mut legal = true;
        for (e, &(i, j)) in edges.iter().enumerate() {
            let pair = ((vertices >> i) & 1) | (((vertices >> j) & 1) << 1);
            if pair == 3 {
                legal = false;
                break;
            }
            incidences |= pair << (2 * e);
        }
        if legal {
            choices.push((vertices.count_ones() as usize, incidences));
        }
    }
    let mut levels = vec![0_u64; 2 * m + 1];
    for retained in 0_usize..1 << (2 * m) {
        let k = 2 * m - retained.count_ones() as usize;
        let mut top = 0;
        for &(v, incidence) in &choices {
            // Independence ensures at most one retained hit per edge.
            let hits = (retained & incidence).count_ones() as usize;
            top = top.max(v + m - hits);
        }
        levels[k] |= 1_u64 << (1 + top);
    }
    levels
        .into_iter()
        .enumerate()
        .map(|(k, bits)| {
            assert_ne!(bits, 0);
            let lo = bits.trailing_zeros() as usize;
            let hi = 63 - bits.leading_zeros() as usize;
            assert_eq!(
                hi - lo + 1,
                bits.count_ones() as usize,
                "gap {edges:?}, k={k}"
            );
            assert!(hi - lo <= cap(m, k), "cap {edges:?}, k={k}");
            (lo, hi)
        })
        .collect()
}

// Enumerate covers inside each induced set, independently of ranges().
fn smallest_cover_preserver(active: usize, g: &[Edge]) -> usize {
    let cover_number = |set: usize| {
        let mut cover = set;
        let mut best = set.count_ones();
        loop {
            let left = set ^ cover;
            if g.iter()
                .all(|&(u, v)| left & (1 << u) == 0 || left & (1 << v) == 0)
            {
                best = best.min(cover.count_ones());
            }
            if cover == 0 {
                return best;
            }
            cover = (cover - 1) & set;
        }
    };
    let target = cover_number(active);
    let mut set = active;
    let mut t = active.count_ones();
    loop {
        if cover_number(set) == target {
            t = t.min(set.count_ones());
        }
        if set == 0 {
            return t as usize;
        }
        set = (set - 1) & active;
    }
}

#[test]
fn all_graphs_through_five_vertices() {
    let mut cases = 0_usize;
    let mut graphs = 0;
    let mut budgets = 0;
    let mut stars = 0;
    let mut sharp_counts = [0; 3];
    for n in 0..=5 {
        let edges: Vec<_> = (0..n)
            .flat_map(|i| (i + 1..n).map(move |j| (i, j)))
            .collect();
        let mut patterns = 0;
        for mask in 0_usize..1 << edges.len() {
            let g: Vec<_> = edges
                .iter()
                .enumerate()
                .filter(|(i, _)| mask & (1 << i) != 0)
                .map(|(_, e)| *e)
                .collect();
            let result = ranges(n, &g);
            if !g.is_empty() {
                let mut deg = vec![0usize; n];
                for &(u, v) in &g {
                    deg[u] += 1;
                    deg[v] += 1;
                }
                let p = g
                    .iter()
                    .filter(|&&(u, v)| deg[u] == 1 || deg[v] == 1)
                    .count();
                let active = g
                    .iter()
                    .fold(0usize, |set, &(u, v)| set | (1 << u) | (1 << v));
                let q = active.count_ones() as usize;
                let t = smallest_cover_preserver(active, &g);
                let m = g.len();
                let mut every = true;
                for (k, &(lo, hi)) in result.iter().enumerate() {
                    let predicted = match k.cmp(&m) {
                        std::cmp::Ordering::Less => k <= p.min(2 * m - q),
                        std::cmp::Ordering::Equal => p == m && q <= m + 2,
                        std::cmp::Ordering::Greater => 2 * m - k <= q - t,
                    };
                    let sharp = hi - lo == cap(m, k);
                    assert_eq!(sharp, predicted, "equality {g:?}, k={k}");
                    budgets += 1;
                    if sharp {
                        let index = usize::from(k >= m) + usize::from(k > m);
                        sharp_counts[index] += 1;
                    }
                    every &= sharp;
                }
                stars += usize::from(every);
                assert_eq!(every, deg.contains(&m), "all budgets {g:?}");
            }
            assert_eq!(result[0].0, result[0].1);
            assert_eq!(result.last().unwrap().0, result.last().unwrap().1);
            patterns += 1_usize << (2 * g.len());
            graphs += 1;
        }
        assert_eq!(patterns, 5_usize.pow(edges.len() as u32));
        cases += patterns;
        println!("n={n}  graph and incidence patterns={patterns}");
    }
    assert_eq!(graphs, 1100);
    assert_eq!(
        (budgets, stars, sharp_counts),
        (11744, 94, [2198, 142, 1910])
    );
    println!("budgets={budgets} stars={stars} sharp counts={sharp_counts:?}");
    assert_eq!(cases, 9_781_382);
}

#[test]
fn stars_reach_every_bound() {
    for m in 0..=8 {
        let edges: Vec<_> = (1..=m).map(|v| (0, v)).collect();
        let pairs = ranges(m + 1, &edges);
        for (k, (lo, hi)) in pairs.iter().copied().enumerate() {
            assert_eq!(hi - lo, cap(m, k), "star m={m}, k={k}");
        }
        if m == 4 {
            assert_eq!(pairs[4], (6, 9));
        }
    }
}

// One representative per multiset of positive leaf counts. Keep a
// separate isolated vertex to check the additive shift in both endpoints.
#[test]
fn star_forests_through_seven_edges() {
    fn check(parts: &[usize]) {
        let m: usize = parts.iter().sum();
        let c = parts.len();
        let mut edges = Vec::new();
        let mut next = c;
        for (center, &leaves) in parts.iter().enumerate() {
            for _ in 0..leaves {
                edges.push((center, next));
                next += 1;
            }
        }
        let base = 1 + m + 1;
        for (k, actual) in ranges(next + 1, &edges).into_iter().enumerate() {
            let f = (m + c).saturating_sub(2 * m - k);
            let small = f.div_ceil(2).max(f.saturating_sub(c));
            let large = k.min(m);
            assert_eq!(
                actual,
                (base + small, base + large),
                "parts={parts:?}, k={k}"
            );
        }
    }
    fn visit(parts: &mut Vec<usize>, left: usize, start: usize) -> usize {
        if left == 0 {
            check(parts);
            return 1;
        }
        let mut count = 0;
        for leaves in start..=left {
            parts.push(leaves);
            count += visit(parts, left - leaves, leaves);
            parts.pop();
        }
        count
    }
    let mut total = 0;
    for (m, expected) in [1, 1, 2, 3, 5, 7, 11, 15].into_iter().enumerate() {
        let count = visit(&mut Vec::new(), m, 1);
        assert_eq!(count, expected);
        total += count;
    }
    assert_eq!(total, 45);
    println!("star forest shapes through seven edges={total}");
}

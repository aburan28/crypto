//! Exact checks for Boolean graph presentations. Run with rustc --test -O.
use std::collections::VecDeque;

type Edge = (usize, usize);
type Series = Vec<usize>;

fn edges(n: usize) -> Vec<Edge> {
    (0..n)
        .flat_map(|i| (i + 1..n).map(move |j| (i, j)))
        .collect()
}

// A triple (i,j,k) stands for z_i z_j - z_k.
fn equations(n: usize, graph: &[Edge]) -> Vec<(usize, usize, usize)> {
    let mut eq: Vec<_> = (0..n + graph.len()).map(|v| (v, v, v)).collect();
    for (e, &(i, j)) in graph.iter().enumerate() {
        let u = n + e;
        eq.extend([(i, j, u), (i, u, u), (j, u, u)]);
    }
    eq
}

// Count squarefree monomials by including or excluding the first variable.
// Including it rules out every variable paired with it in a leading form.
fn listed(n: usize, graph: &[Edge]) -> Series {
    count_monomials(n + graph.len(), equations(n, graph))
}

fn count_monomials(vars: usize, forms: Vec<(usize, usize, usize)>) -> Series {
    let mut forbidden = vec![0usize; vars];
    for (i, j, _) in forms {
        assert_eq!(forbidden[i] & (1 << j), 0);
        forbidden[i] |= 1 << j;
        forbidden[j] |= 1 << i;
    }
    assert!(forbidden.iter().enumerate().all(|(i, m)| m & (1 << i) != 0));
    fn visit(remaining: usize, degree: usize, forbidden: &[usize], h: &mut Series) {
        if remaining == 0 {
            if h.len() <= degree {
                h.resize(degree + 1, 0);
            }
            h[degree] += 1;
            return;
        }
        let i = remaining.trailing_zeros() as usize;
        visit(remaining & (remaining - 1), degree, forbidden, h);
        visit(remaining & !forbidden[i], degree + 1, forbidden, h);
    }
    let mut h = vec![];
    visit((1 << vars) - 1, 0, &forbidden, &mut h);
    h
}

// Multiplication in the squarefree function basis is union of supports.
fn distances(n: usize, graph: &[Edge]) -> Vec<usize> {
    let mut factors: Vec<_> = (0..n).map(|v| 1usize << v).collect();
    factors.extend(graph.iter().map(|&(i, j)| (1usize << i) | (1usize << j)));
    let mut d = vec![usize::MAX; 1 << n];
    d[0] = 0;
    let mut queue = VecDeque::from([0]);
    while let Some(a) = queue.pop_front() {
        for b in &factors {
            if d[a | b] == usize::MAX {
                d[a | b] = d[a] + 1;
                queue.push_back(a | b);
            }
        }
    }
    d
}

fn histogram(d: &[usize]) -> Series {
    let mut h = vec![0; d.iter().max().unwrap() + 1];
    for &k in d {
        h[k] += 1;
    }
    h
}

fn check_graph(n: usize, graph: &[Edge]) -> (usize, usize, usize) {
    let mut degree = vec![0; n];
    for &(i, j) in graph {
        degree[i] += 1;
        degree[j] += 1;
    }
    let costs = distances(n, graph);
    let mut nu = vec![0; 1 << n];
    let mut predicted = vec![];
    for a in 0usize..1 << n {
        let mut free = 0;
        for &(i, j) in graph {
            let e = (1 << i) | (1 << j);
            if a & e == e {
                nu[a] = nu[a].max(1 + nu[a ^ e]);
            }
            if a & e == 0 {
                free += 1;
            }
        }
        let size = a.count_ones() as usize;
        assert_eq!(costs[a], size - nu[a], "{graph:?}, subset {a}");
        if nu[a] == 0 {
            // Add t^size (1+t)^free for this independent set.
            if predicted.len() <= size + free {
                predicted.resize(size + free + 1, 0);
            }
            let mut choose = 1;
            for k in 0..=free {
                predicted[size + k] += choose;
                choose = choose * (free - k) / (k + 1);
            }
        }
    }
    let full = histogram(&costs);
    let top = listed(n, graph);
    assert_eq!(top, predicted, "{graph:?}");
    assert_eq!(full.len(), n + 1 - nu.last().unwrap());
    assert_eq!(
        top.len(),
        1 + graph.len() + degree.iter().filter(|&&d| d == 0).count()
    );
    let stars = graph.iter().all(|&(i, j)| degree[i] == 1 || degree[j] == 1);
    let matching = degree.iter().all(|&d| d <= 1);
    assert_eq!(top.len() == full.len(), stars);
    assert_eq!(top == full, matching);
    (stars as usize, matching as usize, top.len() - full.len())
}

#[test]
fn all_graphs() {
    let expected = [
        (1, 1, 0),
        (1, 1, 0),
        (2, 2, 0),
        (7, 4, 1),
        (26, 10, 4),
        (111, 26, 7),
        (562, 76, 12),
    ];
    let mut total = 0;
    for (n, row) in expected.into_iter().enumerate() {
        let pairs = edges(n);
        let mut counts = (0, 0, 0);
        for id in 0usize..1 << pairs.len() {
            let graph: Vec<_> = pairs
                .iter()
                .enumerate()
                .filter(|(k, _)| id & (1 << k) != 0)
                .map(|(_, e)| *e)
                .collect();
            let (a, b, g) = check_graph(n, &graph);
            counts.0 += a;
            counts.1 += b;
            counts.2 = counts.2.max(g);
            total += 1;
        }
        assert_eq!(counts, row);
        println!(
            "n={n}  graphs={}  equal thresholds, equal series, max gap = {counts:?}",
            1usize << pairs.len()
        );
    }
    assert_eq!(total, 33868);
}

// Rank increments from squarefree evaluation columns, without a matching formula.
fn ranks(points: &[[usize; 6]], p: usize) -> Series {
    let mut pivots: Vec<Option<Vec<usize>>> = vec![None; points.len()];
    let mut gains = vec![];
    for d in 0..=6 {
        let mut gain = 0;
        for mask in (0usize..64).filter(|m| m.count_ones() == d) {
            let mut col: Vec<_> = points
                .iter()
                .map(|z| {
                    (0..6)
                        .filter(|&i| mask & (1 << i) != 0)
                        .fold(1, |a, i| a * z[i] % p)
                })
                .collect();
            for (j, row) in pivots.iter_mut().enumerate() {
                let lead = col[j];
                if lead == 0 {
                    continue;
                }
                if let Some(basis) = row {
                    // Cross-multiply to avoid an inverse.
                    let pivot = basis[j];
                    for (a, b) in col.iter_mut().zip(basis) {
                        *a = (*a * pivot + p * p - lead * *b) % p;
                    }
                } else {
                    *row = Some(col);
                    gain += 1;
                    break;
                }
            }
        }
        gains.push(gain);
        if pivots.iter().all(Option::is_some) {
            return gains;
        }
    }
    panic!("monomials did not span the point functions")
}

#[test]
fn ambient_field_checks() {
    for (graph, full, top) in [
        ([(0, 1), (2, 3)], vec![1, 6, 9], vec![1, 6, 9]),
        ([(0, 1), (0, 2)], vec![1, 6, 7, 2], vec![1, 6, 9, 4]),
    ] {
        let eq = equations(4, &graph);
        assert_eq!(eq.len(), 12);
        assert_eq!(listed(4, &graph), top);
        for p in [2usize, 3, 5, 7] {
            let mut fibers = [0; 16];
            let mut points = vec![];
            for mut index in 0..p.pow(6) {
                let z: [usize; 6] = std::array::from_fn(|_| {
                    let a = index % p;
                    index /= p;
                    a
                });
                if eq.iter().all(|&(i, j, k)| z[i] * z[j] % p == z[k]) {
                    assert!(z.iter().all(|&a| a <= 1));
                    let x = z[..4].iter().fold(0, |a, b| 2 * a + b);
                    fibers[x] += 1;
                    points.push(z);
                }
            }
            assert_eq!(fibers, [1; 16]);
            assert_eq!(ranks(&points, p), full);
        }
    }
}

// Bit 2e removes the first endpoint incidence of edge e, bit 2e+1 the second.
fn after_omissions(n: usize, graph: &[Edge], omitted: usize) -> Series {
    let mut incidence = 0;
    let mut eq = equations(n, graph);
    eq.retain(|&(v, u, _)| {
        if v < n && u >= n {
            let retain = omitted & (1 << incidence) == 0;
            incidence += 1;
            retain
        } else {
            true
        }
    });
    assert_eq!(incidence, 2 * graph.len());
    assert_eq!(
        eq.len() + omitted.count_ones() as usize,
        n + 4 * graph.len()
    );
    count_monomials(n + graph.len(), eq)
}

fn omission_formula(n: usize, graph: &[Edge], omitted: usize) -> (Series, usize) {
    let mut retained = vec![0; n];
    for (e, &(i, j)) in graph.iter().enumerate() {
        if omitted & (1 << (2 * e)) == 0 {
            retained[i] += 1;
        }
        if omitted & (1 << (2 * e + 1)) == 0 {
            retained[j] += 1;
        }
    }
    let mut h = vec![];
    let mut alpha = 0;
    for subset in 0usize..1 << n {
        if graph
            .iter()
            .any(|&(i, j)| subset & (1 << i) != 0 && subset & (1 << j) != 0)
        {
            continue;
        }
        let k = subset.count_ones() as usize;
        let blocked: usize = retained
            .iter()
            .enumerate()
            .filter(|(i, _)| subset & (1 << i) != 0)
            .map(|(_, count)| *count)
            .sum();
        if blocked == 0 {
            alpha = alpha.max(k);
        }
        let free = graph.len() - blocked;
        if h.len() <= k + free {
            h.resize(k + free + 1, 0);
        }
        let mut choose = 1;
        for d in 0..=free {
            h[k + d] += choose;
            choose = choose * (free - d) / (d + 1);
        }
    }
    (h, graph.len() + alpha + 1)
}

#[test]
fn all_omissions() {
    let mut total = 0;
    for n in 0..=4 {
        let pairs = edges(n);
        let mut count = 0;
        for id in 0usize..1 << pairs.len() {
            let g: Vec<_> = pairs
                .iter()
                .enumerate()
                .filter(|(i, _)| id & (1 << i) != 0)
                .map(|(_, e)| *e)
                .collect();
            let original = listed(n, &g);
            let mut observed = vec![std::collections::BTreeSet::new(); 2 * g.len() + 1];
            for mask in 0usize..1 << (2 * g.len()) {
                let actual = after_omissions(n, &g, mask);
                let (h, d) = omission_formula(n, &g, mask);
                assert_eq!(actual, h, "{g:?}, mask {mask}");
                assert_eq!(actual.len(), d);
                observed[mask.count_ones() as usize].insert(d);
                assert_eq!(
                    actual.get(2).copied().unwrap_or(0),
                    original.get(2).copied().unwrap_or(0) + mask.count_ones() as usize
                );
                count += 1;
            }
            for (k, values) in observed.into_iter().enumerate() {
                let (lo, hi) = range(n, &g, k);
                assert_eq!(
                    values.into_iter().collect::<Vec<_>>(),
                    (lo..=hi).collect::<Vec<_>>(),
                    "{g:?}, k={k}"
                );
            }
        }
        assert_eq!(count, 5usize.pow(pairs.len() as u32));
        total += count;
    }
    assert_eq!(total, 15757);
    let g = [(0, 1), (2, 3)];
    assert_eq!(after_omissions(4, &g, 0b0011), [1, 6, 11, 6]);
    assert_eq!(after_omissions(4, &g, 0b0101), [1, 6, 11, 6, 1]);
}

// Predict the two extrema without enumerating incidence masks.
// Isolated vertices contribute separately to every independence number.
fn range(n: usize, g: &[Edge], k: usize) -> (usize, usize) {
    let mut degree = vec![0usize; n];
    for &(i, j) in g {
        degree[i] += 1;
        degree[j] += 1;
    }
    let active = (0..n)
        .filter(|&v| degree[v] > 0)
        .fold(0usize, |m, v| m | (1 << v));
    let q = active.count_ones() as usize;
    let forced = q.saturating_sub(2 * g.len() - k);
    let mut alpha = vec![0usize; 1 << n];
    let (mut lo, mut hi) = (n, 0);
    for s in 0usize..1 << n {
        if s & !active != 0 {
            continue;
        }
        let size = s.count_ones() as usize;
        if let Some(&(i, j)) = g
            .iter()
            .find(|&&(i, j)| s & (1 << i) != 0 && s & (1 << j) != 0)
        {
            alpha[s] = alpha[s ^ (1 << i)].max(alpha[s ^ (1 << j)]);
        } else {
            alpha[s] = size;
            let cost: usize = (0..n)
                .filter(|&i| s & (1 << i) != 0)
                .map(|i| degree[i])
                .sum();
            if cost <= k {
                hi = hi.max(size);
            }
        }
        if size == forced {
            lo = lo.min(alpha[s]);
        }
    }
    let base = 1 + g.len() + n - q;
    (base + lo, base + hi)
}

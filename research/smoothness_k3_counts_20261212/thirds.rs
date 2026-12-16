//! A fractional separation on 38 rows. All weights use integer thirds.
use super::{Row, END};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;

pub(super) fn check(
    d: &str,
    rows: &[Row],
    zero: &[bool],
    pure: &[usize],
    required: &[usize],
    base: &BTreeSet<usize>,
    masks: &BTreeMap<usize, usize>,
) {
    let subset = 3547usize;
    let best = masks
        .values()
        .flat_map(|a| masks.values().map(move |b| ((a | b) & subset).count_ones()))
        .max()
        .unwrap();
    let bound = subset.count_ones() - best;
    assert_eq!(bound, 4);
    let mut val = vec![0usize; END];
    let (a, b) = rows[276][44];
    assert!(zero[a] && zero[b]);
    for &j in base {
        val[j] = 3;
    }
    val[a] = 3;
    val[b] = 3;
    for (j, c) in [(28132, 2), (29858, 1), (31291, 1), (31626, 1), (31286, 1)] {
        assert!(masks.contains_key(&j));
        val[j] = c;
    }
    let mut degree = vec![0; END];
    for &i in pure {
        for &(u, v) in &rows[i] {
            degree[u] += 1;
            degree[v] += 1;
        }
    }
    assert_eq!((degree[a], degree[b]), (0, 0));
    let mut paid = vec![];
    for (k, c) in [1, 1, 3, 3, 3, 3, 1, 0, 0, 3, 1, 1].into_iter().enumerate() {
        if c == 0 {
            continue;
        }
        let &(u, v) = rows[pure[k]]
            .iter()
            .filter(|&&(u, v)| u != v && zero[u] && zero[v] && val[u] == 0 && val[v] == 0)
            .min_by_key(|&&(u, v)| degree[u] + degree[v])
            .unwrap();
        paid.push((k, u, v, c));
        val[u] = c;
        val[v] = c;
    }
    let mut need = 84 - val.iter().sum::<usize>();
    for j in super::FIRST..END {
        if zero[j] && val[j] == 0 && degree[j] == 0 {
            val[j] = need.min(3);
            need -= val[j];
        }
    }
    assert_eq!(need, 0);
    assert_eq!(val.iter().sum::<usize>(), 84);
    assert!(val.iter().all(|&t| t <= 3));
    for &(u, v) in &rows[276] {
        if !zero[u] {
            assert!(val[u] + val[v] <= 3);
        }
    }
    assert_eq!(
        val.iter()
            .zip(zero)
            .filter(|(_, z)| **z)
            .map(|(&c, _)| c)
            .sum::<usize>(),
        66
    );
    let mut ledger = std::fs::File::create(format!("{d}/thirds.tsv")).unwrap();
    writeln!(ledger, "slot\tthirds").unwrap();
    for (j, &v) in val.iter().enumerate() {
        if v > 0 {
            writeln!(ledger, "{j}\t{v}").unwrap();
        }
    }
    let mut total = 0;
    // The incidence of the assigned endpoints must have exactly the
    // indicated cost. All other joint edges need a zero-weight endpoint.
    for (k, &i) in pure.iter().enumerate() {
        if subset & (1 << k) == 0 {
            continue;
        }
        for &(u, v) in &rows[i] {
            if u != v {
                total += val[u].min(val[v]);
            }
        }
    }
    assert_eq!(total, 11);
    assert!(total < 3 * bound as usize);

    // Every projection contains all singletons and an endpoint of each
    // designated edge. Endpoints of the designated edges are disjoint
    // from each other, the forced pair and the singleton witnesses used
    // below. Grouping equal-weight ends together gives a lower bound on
    // rounded charge even if projections choose different ends.
    let mut items = vec![];
    let mut used = BTreeSet::new();
    for &j in base.iter().chain(masks.keys()) {
        if val[j] != 0 {
            assert!(used.insert(j));
            items.push((val[j], (j, j)));
        }
    }
    for (_, u, v, c) in paid {
        assert!(used.insert(u) && used.insert(v));
        items.push((c, (u, v)));
    }
    assert!(used.insert(a) && used.insert(b));
    items.push((3, (a, b)));
    let loads = required
        .iter()
        .map(|&i| {
            items
                .iter()
                .map(|&(_, edge)| usize::from(rows[i].contains(&edge)))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut triples = 0;
    for (i, x) in loads.iter().enumerate() {
        assert!(
            items
                .iter()
                .enumerate()
                .map(|(j, &(c, _))| c * x[j])
                .sum::<usize>()
                >= 3
        );
        for (j, y) in loads[..=i].iter().enumerate() {
            for z in &loads[..=j] {
                let weight = items
                    .iter()
                    .enumerate()
                    .map(|(r, &(c, _))| c * ((x[r] + y[r] + z[r] + 1) / 2))
                    .sum::<usize>();
                assert!(weight >= 6);
                triples += 1;
            }
        }
    }
    println!("SEPARATION rows={} triples={triples} weight=84/3 zeros=66/3 subset={subset} joint={total}/3 required={bound}",loads.len());
}

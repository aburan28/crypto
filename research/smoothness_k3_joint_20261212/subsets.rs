//! Small exact subproblems, independent of the LP. Run on the same regenerated rows.
use super::{num, read, Row, END, FIRST};
use std::collections::{BTreeMap, BTreeSet};
pub(super) fn inspect(d: &str, rows: &[Row]) -> (BTreeSet<usize>, BTreeSet<usize>) {
    let mut kind = vec![usize::MAX; END];
    for l in read(format!("{d}/top/pool-4.tsv")).lines().skip(1) {
        let (id, label) = l.split_once('\t').unwrap();
        let v = label
            .split(',')
            .map(|s| s.parse::<i32>().unwrap())
            .collect::<Vec<_>>();
        assert_eq!(v.len(), 10);
        kind[num(id)] = v[8].unsigned_abs() as usize;
    }
    assert!(kind[FIRST..].iter().all(|&k| k <= 2));
    let mut a = vec![];
    let mut b = vec![];
    for (i, row) in rows.iter().enumerate() {
        let mut mask = 0;
        for &(x, y) in row {
            if x == y {
                mask |= 1 << kind[x];
            }
        }
        match mask {
            2 => a.push(i),
            6 => b.push(i),
            _ => {}
        }
    }
    assert_eq!((a.len(), b.len()), (24, 12));
    let mut pure_universe = BTreeSet::new();
    let mut single = BTreeMap::new();
    let mut edge = BTreeMap::new();
    for (bit, &i) in a.iter().enumerate() {
        for &(x, y) in &rows[i] {
            pure_universe.extend([x, y]);
            if x == y {
                *single.entry(x).or_insert(0u32) |= 1 << bit;
            } else {
                assert_ne!(kind[x], 1);
                assert_ne!(kind[y], 1);
                *edge.entry((x, y)).or_insert(0u32) |= 1 << bit;
            }
        }
    }
    let largest = single.values().map(|v| v.count_ones()).max().unwrap();
    let max_edge = edge.values().map(|v| v.count_ones()).max().unwrap();
    assert_eq!((largest, max_edge), (10, 2));
    // At most two singletons among four slots can cover at most 22 rows.
    // Three singletons leave no room for both ends of an edge.
    for s in 0..=2 {
        let t = 4 - s;
        assert!(s * largest + t * (t - 1) / 2 * max_edge < 24);
    }
    let mut slots = single.into_iter().collect::<Vec<_>>();
    slots.sort_by_key(|(_, v)| v.count_ones());
    let mut max_three = 0;
    let mut four = 0;
    let mut active = BTreeSet::new();
    for (i, &(x, u)) in slots.iter().enumerate() {
        for (j, &(y, v)) in slots[..i].iter().enumerate() {
            for (k, &(z, w)) in slots[..j].iter().enumerate() {
                let m = u | v | w;
                max_three = max_three.max(m.count_ones());
                if m.count_ones() + w.count_ones() < 24 {
                    continue;
                }
                for &(t, q) in &slots[..k] {
                    if (m | q).count_ones() == 24 {
                        four += 1;
                        active.extend([x, y, z, t]);
                        assert!(
                            x == 22835
                                || y == 22835
                                || z == 22835
                                || t == 22835
                                || x == 28132
                                || y == 28132
                                || z == 28132
                                || t == 28132
                        );
                    }
                }
            }
        }
    }
    assert_eq!((max_three, four, active.len()), (20, 3200, 64));
    println!(
        "PURE rows={} singleton_classes={} triple_max={max_three} fours={four} active={}",
        a.len(),
        slots.len(),
        active.len()
    );

    let mut labels = BTreeSet::new();
    for &i in &b {
        for &(x, y) in &rows[i] {
            labels.extend([x, y]);
        }
    }
    let ids = labels.into_iter().collect::<Vec<_>>();
    let n = ids.len();
    assert_eq!(n, 796);
    let mut single = vec![0u16; n];
    let mut edge = vec![vec![0u16; n]; n];
    let mut possible = vec![0u16; n];
    for (bit, &i) in b.iter().enumerate() {
        for &(x, y) in &rows[i] {
            let u = ids.binary_search(&x).unwrap();
            let v = ids.binary_search(&y).unwrap();
            possible[u] |= 1 << bit;
            possible[v] |= 1 << bit;
            if u == v {
                single[u] |= 1 << bit;
            } else {
                edge[u][v] |= 1 << bit;
                edge[v][u] |= 1 << bit;
            }
        }
    }
    // Free every class in the first subsystem, including all joint endpoints.
    let common = (0..n)
        .filter(|&j| pure_universe.contains(&ids[j]))
        .collect::<Vec<_>>();
    assert_eq!(common.len(), 46);
    let mut free = 0u16;
    let mut paid = single.clone();
    for &j in &common {
        free |= paid[j];
        for k in 0..n {
            paid[k] |= edge[k][j];
        }
    }
    let mut generous = 0;
    let mut order = (0..n).collect::<Vec<_>>();
    order.sort_by_key(|&j| possible[j].count_ones());
    let mut max_three = 0;
    let mut triples = 0u64;
    let mut screened = 0u64;
    let mut count = 0;
    let mut mixed = BTreeSet::new();
    for (i, &x) in order.iter().enumerate() {
        for (j, &y) in order[..i].iter().enumerate() {
            let pair = single[x] | single[y] | edge[x][y];
            for (k, &z) in order[..j].iter().enumerate() {
                let triple = pair | single[z] | edge[x][z] | edge[y][z];
                max_three = max_three.max(triple.count_ones());
                triples += 1;
                let relaxed =
                    free | paid[x] | paid[y] | paid[z] | edge[x][y] | edge[x][z] | edge[y][z];
                generous = generous.max(relaxed.count_ones());
                // A missing row must contain the fourth class. Earlier classes have
                // no larger incidence count than z. This only prunes impossible cases.
                if triple.count_ones() + possible[z].count_ones() < 12 {
                    continue;
                }
                for &t in &order[..k] {
                    if (triple | possible[t]).count_ones() < 12 {
                        continue;
                    }
                    screened += 1;
                    if (triple | single[t] | edge[x][t] | edge[y][t] | edge[z][t]).count_ones()
                        == 12
                    {
                        assert_eq!(
                            (single[x] | single[y] | single[z] | single[t]).count_ones(),
                            12
                        );
                        count += 1;
                        mixed.extend([ids[x], ids[y], ids[z], ids[t]]);
                    }
                }
            }
        }
    }
    assert_eq!((max_three, count, mixed.len()), (11, 38416, 124));
    assert!(mixed.is_disjoint(&active));
    assert_eq!(generous, 11);
    println!(
        "DISJOINT first={} second={} shared={} relaxed_triple_max={generous} joint_lower=8",
        pure_universe.len(),
        n - common.len(),
        common.len()
    );
    println!("MIXED rows={} classes={n} triples={triples} triple_max={max_three} tested_fours={screened} fours={count} active={}",b.len(),mixed.len());
    std::fs::write(
        format!("{d}/active-mixed"),
        mixed.iter().map(|j| format!("{j}\n")).collect::<String>(),
    )
    .unwrap();
    (ids.into_iter().collect(), mixed)
}

//! Factor the four-class covers of the twelve mixed rows into two pair families.
use super::{num, read, Row, END};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
pub(super) fn check(d: &str, rows: &[Row], u: &BTreeSet<usize>, active: &BTreeSet<usize>) {
    let mut g = vec![usize::MAX; END];
    for l in read(format!("{d}/top/pool-4.tsv")).lines().skip(1) {
        let (id, label) = l.split_once('\t').unwrap();
        g[num(id)] = label
            .split(',')
            .nth(8)
            .unwrap()
            .parse::<i32>()
            .unwrap()
            .unsigned_abs() as usize;
    }
    assert!(u.iter().all(|&j| g[j] > 0));
    let mut hits = BTreeMap::<usize, u16>::new();
    let mut ids = vec![];
    for (i, r) in rows.iter().enumerate() {
        let mut kinds = 0;
        for &(a, b) in r {
            if a == b {
                kinds |= 1 << g[a];
            }
        }
        if kinds != 6 {
            continue;
        }
        for &(a, b) in r {
            if a == b && active.contains(&a) {
                *hits.entry(a).or_default() |= 1 << ids.len();
            }
        }
        ids.push(i + 1);
    }
    assert_eq!(ids.len(), 12);
    assert!(hits.keys().eq(active));
    let mut groups = [vec![], vec![]];
    for (&j, &mask) in &hits {
        assert!(mask != 0 && (mask & 63 == 0 || mask >> 6 == 0));
        groups[usize::from(mask > 63)].push(j);
    }
    let mut file = std::fs::File::create(format!("{d}/mixed-pairs.tsv")).unwrap();
    writeln!(file, "half\tfirst\tsecond\tfirst_mask\tsecond_mask").unwrap();
    let mut product = 1;
    for (k, group) in groups.iter().enumerate() {
        assert_eq!(group.len(), 62);
        let mut n = 0;
        let mut used = BTreeSet::new();
        for (i, &b) in group.iter().enumerate() {
            for &a in &group[..i] {
                if hits[&a] | hits[&b] == 63 << (6 * k) {
                    n += 1;
                    used.extend([a, b]);
                    writeln!(file, "{k}\t{a}\t{b}\t{}\t{}", hits[&a], hits[&b]).unwrap();
                }
            }
        }
        assert!(used.iter().eq(group));
        assert_eq!(n, 196);
        product *= n;
    }
    // Independent subset enumeration already counted all covers, including
    // joint edges. Each of these products is distinct and covers by singletons.
    assert_eq!(product, 38416);
    let mut counts = [0usize; 4];
    for &(a, b) in &rows[276] {
        assert_eq!(g[a], g[b]);
        let endpoints = [a, b];
        if g[a] == 0 {
            counts[0] += 1;
        } else if endpoints
            .iter()
            .any(|j| u.contains(j) && !active.contains(j))
        {
            counts[3] += 1;
        } else if endpoints.iter().any(|j| active.contains(j)) {
            counts[2] += 1;
        } else {
            counts[1] += 1;
        }
    }
    assert_eq!(counts, [96, 32, 2, 46]);
    println!("PRODUCT rows={ids:?} halves=2 pairs_each=196 product={product} forced={counts:?}");
}

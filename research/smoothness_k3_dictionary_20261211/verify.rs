//! Standalone finite certificate checker. The full replay independently
//! regenerates the input orbits and their minimum lifts from the surface models.
use std::collections::{BTreeMap, BTreeSet, HashSet};
type V = [i32; 10];
fn add(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] + b[i])
}
fn neg(v: V) -> V {
    v.map(|a| -a)
}
fn ints(s: &str) -> Vec<i32> {
    if matches!(s, "" | "-") {
        return vec![];
    }
    s.split(',').map(|v| v.parse().unwrap()).collect()
}
fn file(name: &str, id: usize) -> String {
    std::fs::read_to_string(format!("records/{name}-{id}.tsv")).unwrap()
}
fn height(v: V) -> i32 {
    let u = &v[..8];
    let a = u.iter().sum::<i32>();
    let b = u.iter().map(|z| z * z).sum::<i32>();
    assert!(u.iter().all(|z| (z - u[0]) % 3 == 0));
    let (r, j) = (v[8], v[9]);
    // Expanded Gram form on these four fixtures. The extra direction occurs
    // only on ID 7. In the other three lattices j is identically zero.
    let h = 2 * (a * a + b)
        + 6 * ((2 * a - u[0]) * r - (u[0] + u[6] + u[7]) * j)
        + 9 * (4 * r * r + 8 * j * j + 2 * r * j);
    assert_eq!(h % 9, 0);
    h / 9
}

struct Record {
    key: [i32; 3],
    labels: Vec<V>,
}
fn targets(id: usize) -> Vec<Record> {
    let mut unique = BTreeSet::new();
    let mut count = 0;
    let mut result = vec![];
    for line in file("ties", id).lines().skip(1) {
        let row = line.split('\t').collect::<Vec<_>>();
        let key: [i32; 3] = std::array::from_fn(|i| row[i].parse().unwrap());
        assert!(unique.insert(key));
        count += if key[2] == 0 { 1 } else { 2 };
        let (chunks, rest) = row[4].as_bytes().as_chunks::<10>();
        assert!(rest.is_empty() && !chunks.is_empty());
        let labels = chunks
            .iter()
            .map(|a| {
                let v = a.map(|c| (c as char).to_digit(36).unwrap() as i32 - 18);
                assert!(id == 7 || v[9] == 0);
                assert_eq!(height(v).to_string(), row[3]);
                v
            })
            .collect::<Vec<_>>();
        assert!(labels.windows(2).all(|w| w[0] < w[1]));
        result.push(Record { key, labels });
    }
    assert_eq!(
        count,
        match id {
            4 => 1614,
            5 => 0,
            7 => 2,
            8 => 116,
            _ => unreachable!(),
        }
    );
    result
}

// Every nontrivial transition increases the unsigned mask. This topological
// order computes the exact number of sets needed on the restricted universe.
fn bound(k: usize, columns: &BTreeSet<usize>) -> i32 {
    assert!(k <= 16);
    let all = (1usize << k) - 1;
    let mut dp = vec![i32::MAX; all + 1];
    dp[0] = 0;
    for a in 0..all {
        if dp[a] == i32::MAX {
            continue;
        }
        for &b in columns {
            dp[a | b] = dp[a | b].min(dp[a] + 1)
        }
    }
    if dp[all] == i32::MAX {
        -1
    } else {
        dp[all]
    }
}

fn verify(id: usize) {
    let rows = targets(id);
    let mut atoms = BTreeMap::new();
    for (i, line) in std::fs::read_to_string("records/atoms.tsv")
        .unwrap()
        .lines()
        .enumerate()
    {
        let v: V = ints(line).try_into().unwrap();
        assert_eq!((height(v), v[9]), (4, 0));
        atoms.insert(i as i32 + 1, v);
    }
    assert_eq!(atoms.len(), 272);
    for i in 1..=272 {
        assert_eq!(atoms[&(273 - i)], neg(atoms[&i]))
    }
    if id == 7 {
        for s in [-1, 1] {
            let mut v = [0; 10];
            v[9] = s;
            atoms.insert(1000 * s, v);
        }
    }
    let atom_set = atoms.values().copied().collect::<BTreeSet<_>>();
    assert_eq!(atoms.len(), atom_set.len());
    assert!(atom_set.iter().all(|&a| atom_set.contains(&neg(a))));
    // Ordered Cartesian products, independent of the producer's ordered-index loops.
    let mut pairs = BTreeSet::new();
    for &a in &atom_set {
        for &b in &atom_set {
            pairs.insert(add(a, b));
        }
    }
    let mut triples = HashSet::new();
    for &v in &pairs {
        for &a in &atom_set {
            triples.insert(add(a, v));
        }
    }
    let covers = |v: V, r: &Record| {
        r.labels
            .iter()
            .any(|&t| triples.contains(&add(t, v)) || triples.contains(&add(t, neg(v))))
    };
    let sum = |a: &str| ints(a).iter().fold([0; 10], |v, i| add(v, atoms[i]));
    let mut dict = BTreeMap::new();
    let mut main = BTreeSet::new();
    for line in file("generators", id).lines().skip(1) {
        let row = line.split('\t').collect::<Vec<_>>();
        let j = row[0].parse::<i32>().unwrap();
        let v: V = ints(row[4]).try_into().unwrap();
        assert!(j > 0 && v > [0; 10] && pairs.contains(&v));
        assert_eq!(height(v).to_string(), row[2]);
        assert_eq!(ints(row[3]).len(), 2);
        assert_eq!(sum(row[3]), v);
        assert!(dict.insert(j, v).is_none());
        if row[1] == "1" {
            main.insert(j);
        }
    }
    let mut best = i32::MAX;
    let mut sharp = 0;
    let mut caps = BTreeSet::new();
    for line in file("proof", id).lines().skip(1) {
        let fields = line.split('\t').collect::<Vec<_>>();
        let cap = fields[0].parse::<i32>().unwrap();
        assert!(caps.insert(cap));
        let claim = fields[1].parse::<i32>().unwrap();
        let selected = ints(fields[2]);
        if claim >= 0 {
            if claim < best {
                assert!(main.len() as i32 <= claim);
            }
            assert_eq!(selected.len() as i32, claim);
            assert!(selected.iter().all(|j| height(dict[j]) <= cap));
            assert!(rows
                .iter()
                .all(|r| selected.iter().any(|j| covers(dict[j], r))));
            if claim < best {
                sharp = cap
            }
            best = best.min(claim);
        }
        let core = ints(fields[3]);
        assert_eq!(core.iter().collect::<BTreeSet<_>>().len(), core.len());
        assert!(core.len() <= 16);
        let mut patterns = BTreeSet::new();
        for &v in &pairs {
            if v == [0; 10] || height(v) > cap {
                continue;
            }
            let mut mask = 0usize;
            for (bit, &i) in core.iter().enumerate() {
                if covers(v, &rows[i as usize]) {
                    mask |= 1 << bit
                }
            }
            if mask > 0 {
                patterns.insert(mask);
            }
        }
        let lower = bound(core.len(), &patterns);
        assert_eq!(lower, claim);
        println!(
            "CHECK {id} cap={cap} lower={lower} core={} patterns={} states={}",
            core.len(),
            patterns.len(),
            1 << core.len()
        );
    }
    assert!(pairs.iter().all(|&a| caps.contains(&height(a))));
    assert_eq!(best, main.len() as i32);
    assert_eq!(
        sharp,
        main.iter().map(|j| height(dict[j])).max().unwrap_or(0)
    );
    let lookup = file("lookup", id);
    assert_eq!(lookup.lines().count(), rows.len() + 1);
    for (r, line) in rows.iter().zip(lookup.lines().skip(1)) {
        let a = line.split('\t').collect::<Vec<_>>();
        assert_eq!(r.key, std::array::from_fn(|i| a[i].parse().unwrap()));
        let j = a[3].parse::<i32>().unwrap();
        assert!(main.contains(&j.abs()));
        let v = dict[&j.abs()].map(|x| x * j.signum());
        assert_eq!(ints(a[4]).len(), 3);
        assert_eq!(add(v, sum(a[4])), r.labels[a[5].parse::<usize>().unwrap()]);
    }
}
fn main() {
    for id in [4, 5, 7, 8] {
        verify(id)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn disconnected_and_overlapping() {
        assert_eq!(bound(0, &BTreeSet::new()), 0);
        assert_eq!(bound(3, &BTreeSet::from([3, 6])), 2);
        assert_eq!(bound(4, &BTreeSet::from([3, 6])), -1);
        assert_eq!(bound(3, &BTreeSet::from([7, 1])), 1);
    }
}

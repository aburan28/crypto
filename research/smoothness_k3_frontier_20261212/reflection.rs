//! Check the reflection as an automorphism of the support incidence data.
//! No symmetry assumptions about the dictionary enter the packing proofs.
use std::collections::{BTreeMap, BTreeSet};
use std::fs::read_to_string;
type Edge = [usize; 2];
type Label = [i32; 10];
const FIRST: usize = 15504;
const END: usize = 31792;
fn reflect(mut v: Label) -> Label {
    let n = v[8];
    for (x, t) in v.iter_mut().zip([2, -1, -1, -1, -1, -1, -1, -1, 2, 0]) {
        *x -= n * t;
    }
    if *v.iter().find(|&&x| x != 0).unwrap() < 0 {
        v = v.map(|x| -x);
    }
    v
}
fn edge([a, b]: Edge, map: &[usize]) -> Edge {
    let (x, y) = (map[a], map[b]);
    [x.min(y), x.max(y)]
}
fn main() {
    let mut labels = BTreeMap::new();
    for line in read_to_string("top/pool-4.tsv").unwrap().lines().skip(1) {
        let (id, label) = line.split_once('\t').unwrap();
        let v: Label = label
            .split(',')
            .map(|s| s.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        let j = id.parse::<usize>().unwrap();
        assert_eq!(j, FIRST + labels.len());
        assert!(labels.insert(v, j).is_none());
    }
    assert_eq!(labels.len(), END - FIRST);
    let mut map = vec![0; END];
    let mut zeros = 0;
    for (&v, &j) in &labels {
        let w = reflect(v);
        assert_eq!(reflect(w), v);
        map[j] = labels[&w];
        assert_eq!(map[j] == j, v[8] == 0);
        zeros += usize::from(v[8] == 0);
    }
    assert_eq!(zeros, 8640);
    let mut rows = BTreeMap::<Vec<Edge>, Vec<usize>>::new();
    let mut forced = vec![];
    for (i, line) in read_to_string("top/support-4.tsv")
        .unwrap()
        .lines()
        .skip(1)
        .enumerate()
    {
        let mut f = line.split('\t');
        assert_eq!(i + 1, f.next().unwrap().parse::<usize>().unwrap());
        let mut row = f
            .nth(1)
            .unwrap()
            .split(';')
            .map(|t| {
                let mut ids = t.split(',').map(|s| s.parse::<usize>().unwrap());
                let a = ids.next().unwrap();
                let b = ids.next().unwrap_or(a);
                assert!(FIRST <= a && a <= b && b < END && ids.next().is_none());
                [a, b]
            })
            .collect::<Vec<_>>();
        if i == 276 {
            forced = row.clone();
        }
        row.sort_unstable();
        rows.entry(row).or_default().push(i + 1);
    }
    // For repeated rows pair the r-th occurrence with the r-th occurrence.
    let mut permutation = vec![0; 2138];
    for (row, ids) in &rows {
        let mut image = row.iter().map(|&e| edge(e, &map)).collect::<Vec<_>>();
        image.sort_unstable();
        let dest = &rows[&image];
        assert_eq!(ids.len(), dest.len());
        for (&i, &j) in ids.iter().zip(dest) {
            permutation[i] = j;
        }
    }
    assert!((1..=2137).all(|i| permutation[permutation[i]] == i));
    let fixed = (1..=2137).filter(|&i| permutation[i] == i).count();
    assert_eq!(fixed, 51);
    let active = read_to_string("active-mixed")
        .unwrap()
        .split_whitespace()
        .map(|s| s.parse::<usize>().unwrap())
        .collect::<BTreeSet<_>>();
    assert_eq!(active.len(), 124);
    assert!(active.iter().all(|&j| active.contains(&map[j])));
    assert_eq!(forced.len(), 176);
    let mut ledger = String::from("index0\timage0\ta\tb\timage_a\timage_b\n");
    let mut invariant = 0;
    for (q, &e) in forced.iter().enumerate() {
        let id = forced.iter().position(|&x| x == edge(e, &map)).unwrap();
        assert_eq!(edge(forced[id], &map), e);
        let [a, b] = e;
        let [x, y] = [map[a], map[b]];
        assert_eq!(q == id, a == x && b == y);
        invariant += usize::from(q == id);
        ledger += &format!("{q}\t{id}\t{a}\t{b}\t{x}\t{y}\n");
    }
    assert_eq!(invariant, 96);
    std::fs::write("reflection.tsv", ledger).unwrap();
    println!("REFLECTION fixed_classes={zeros} fixed_rows={fixed} fixed_pairs={invariant} pair_orbits={}",(forced.len()+invariant)/2);
}

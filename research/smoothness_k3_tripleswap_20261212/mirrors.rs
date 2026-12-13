//! Build the reflected controls from the checked paid-class permutation.
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{read_to_string, write};
fn main() {
    let mut labels = BTreeMap::new();
    let mut ids = BTreeMap::new();
    for l in read_to_string("top/pool-4.tsv").unwrap().lines().skip(1) {
        let (i, v) = l.split_once('\t').unwrap();
        let i = i.parse::<usize>().unwrap();
        let a: [i32; 10] = v
            .split(',')
            .map(|s| s.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        assert!(labels.insert(i, a).is_none());
        assert!(ids.insert(a, i).is_none());
    }
    let reflect = |j: &usize| {
        let mut a = labels[j];
        let n = a[8];
        for (x, k) in a.iter_mut().zip([2, -1, -1, -1, -1, -1, -1, -1, 2, 0]) {
            *x -= k * n;
        }
        *ids.get(&a).or_else(|| ids.get(&a.map(|x| -x))).unwrap()
    };
    let mut distinct = BTreeSet::new();
    let mut text = String::from("seed\treflected\tchanged\tnonzero\n");
    for i in 0..11 {
        let a = read_to_string(format!("seeds/{i}"))
            .unwrap()
            .lines()
            .map(|s| s.parse::<usize>().unwrap())
            .collect::<BTreeSet<_>>();
        let b = a.iter().map(reflect).collect::<BTreeSet<_>>();
        assert_eq!(a.len(), 34);
        assert_eq!(b.iter().map(reflect).collect::<BTreeSet<_>>(), a);
        write(
            format!("seeds/{}", 11 + i),
            b.iter().map(|j| format!("{j}\n")).collect::<String>(),
        )
        .unwrap();
        text += &format!(
            "{i}\t{}\t{}\t{}\n",
            11 + i,
            a.difference(&b).count(),
            a.iter().filter(|j| labels[j][8] != 0).count()
        );
        assert!(distinct.insert(a) && distinct.insert(b));
    }
    write("seeds.tsv", text).unwrap();
    println!("WITNESSES distinct={}", distinct.len());
}

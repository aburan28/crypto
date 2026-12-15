//! The alphabet and integer height formulas follow the #7864 verifier.
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
#[path = "../smoothness_k3_two_20261211/geometry.rs"]
mod geometry;
use geometry::*;
type V = [i32; 10];
type Letters = BTreeMap<i32, (V, u8)>;
fn inv(v: V) -> V {
    v.map(|x| -x)
}
fn pos(v: V) -> V {
    v.max(inv(v))
}
fn add(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] + b[i])
}
fn nums(s: &str) -> Vec<i32> {
    s.split(',')
        .filter(|x| !x.is_empty())
        .map(|x| x.parse().unwrap())
        .collect()
}
fn label(s: &str) -> V {
    nums(s).try_into().unwrap()
}
fn tsv(dir: &str, prefix: &str, id: usize) -> String {
    std::fs::read_to_string(format!("{dir}/{prefix}-{id}.tsv")).unwrap()
}
fn height(v: V) -> u8 {
    let r = v[8];
    let t = v[9];
    let x = &v[..8];
    let s = x.iter().sum::<i32>();
    let q = 2 * (s * s + x.iter().map(|u| u * u).sum::<i32>())
        + 6 * ((2 * s - x[0]) * r - (x[0] + x[6] + x[7]) * t);
    assert_eq!(q % 9, 0);
    (q / 9 + 4 * r * r + 8 * t * t + 2 * r * t)
        .try_into()
        .unwrap()
}
fn alphabet(id: usize) -> Letters {
    let mut a = Letters::from([(0, ([0; 10], 0))]);
    let atoms =
        std::fs::read_to_string("../smoothness_k3_dictionary_20261211/records/atoms.tsv").unwrap();
    for (k, row) in atoms.lines().enumerate() {
        let v = label(row);
        assert_eq!(height(v), 4);
        a.insert(k as i32 + 1, (v, 0));
    }
    assert_eq!(a.len(), 273);
    if id == 7 {
        for j in [1, -1] {
            let mut v = [0; 10];
            v[9] = j;
            a.insert(j * 1000, (v, 0));
        }
    }
    let base = a.values().map(|x| x.0).collect::<HashSet<_>>();
    let mut pool = BTreeSet::new();
    for &x in &base {
        assert!(base.contains(&inv(x)));
        for &y in &base {
            let z = pos(add(x, y));
            if !base.contains(&z) {
                pool.insert((height(z), z));
            }
        }
    }
    for (i, (h, v)) in pool.into_iter().enumerate() {
        let k = i as i32 + 1001;
        a.insert(k, (v, h));
        a.insert(-k, (inv(v), h));
    }
    a
}

const TRIPLE: i32 = 10000;
fn extend(a: &mut Letters) -> Vec<(V, usize, u8)> {
    let short = a.values().map(|r| r.0).collect::<HashSet<_>>();
    let old = a
        .values()
        .filter(|r| r.1 == 0 && r.0 != [0; 10])
        .map(|r| r.0)
        .collect::<Vec<_>>();
    let mut long = HashSet::new();
    for (i, &x) in old.iter().enumerate() {
        for (j, &y) in old[..=i].iter().enumerate() {
            let xy = add(x, y);
            for &z in &old[..=j] {
                let v = add(xy, z);
                if v > [0; 10] && !short.contains(&v) {
                    long.insert(v);
                }
            }
        }
    }
    let mut sort = long.into_iter().map(|v| (height(v), v)).collect::<Vec<_>>();
    sort.sort_unstable();
    for (n, (h, v)) in sort.into_iter().enumerate() {
        let i = TRIPLE + n as i32;
        a.insert(i, (v, h));
        a.insert(-i, (inv(v), h));
    }
    let mut entries = a
        .iter()
        .map(|(i, &(v, h))| (v, kind(*i), h))
        .collect::<Vec<_>>();
    entries.sort_unstable();
    assert!(entries.windows(2).all(|w| w[0].0 < w[1].0));
    entries
}
fn kind(i: i32) -> usize {
    match i.abs() {
        0 => 0,
        1..=1000 => 1,
        1001..=9999 => 2,
        _ => 3,
    }
}

mod audit;
mod proof;
type W = [i32; 2];
fn rec(id: usize, name: &str) -> Vec<Vec<usize>> {
    tsv("records", name, id)
        .lines()
        .skip(1)
        .map(|s| s.split('\t').map(|x| x.parse().unwrap()).collect())
        .collect()
}
fn compact(id: usize) -> String {
    let mut s = String::new();
    for i in 0..match id {
        4 => 8,
        8 => 2,
        _ => 0,
    } {
        s += &std::fs::read_to_string(format!("records/lifts-{id}-{i:02}.tsv")).unwrap();
    }
    s
}
// Sorted, signed, unpacked letters. Each unordered pair appears once.
fn words(v: V, a: &[(V, i32)], out: &mut BTreeSet<W>) -> usize {
    let (mut i, mut j, mut n) = (0, a.len(), 0);
    while i < j {
        let (x, r) = a[i];
        let (y, s) = a[j - 1];
        n += 1;
        match add(x, y).cmp(&v) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j -= 1,
            std::cmp::Ordering::Equal => {
                assert!(out.insert([r.min(s), r.max(s)]));
                i += 1;
                j -= 1;
            }
        }
    }
    n
}
fn main() {
    let arg = std::env::args().nth(1).unwrap();
    let dir = (arg != "--compact").then_some(arg.as_str());
    for id in [4, 5, 7, 8] {
        let mut a = alphabet(id);
        extend(&mut a);
        let mut pool = BTreeSet::new();
        let mut letters = vec![];
        for (&j, &(v, h)) in &a {
            if kind(j) == 2 || h > 16 {
                continue;
            }
            if h == 16 && j > 0 {
                pool.insert(j as usize);
            }
            letters.push((v, j));
        }
        letters.sort_unstable();
        let cases = compact(id);
        let mut proof = dir.map(|d| proof::Replay::new(d, id, &a));
        let mut audit = audit::Stats::new(id, &pool);
        let mut count = 0;
        let mut checks = 0;
        let mut comparisons = 0;
        for (i, line) in cases.lines().enumerate() {
            let r = line.split('\t').collect::<Vec<_>>();
            let ties = r[5].split(';').map(label).collect::<Vec<_>>();
            assert!(ties.windows(2).all(|w| w[0] < w[1]));
            let mut found = BTreeSet::new();
            for &v in &ties {
                assert_eq!(height(v).to_string(), r[3]);
                comparisons += words(v, &letters, &mut found);
            }
            assert!(!found.is_empty());
            count += found.len();
            if let Some(p) = &mut proof {
                checks += p.check(i, line, &ties, &found, &a);
            }
            audit.add(i + 1, &r, &found, &pool);
        }
        if let Some(p) = proof {
            p.finish(&pool, &a, cases.lines().count());
        }
        audit.finish(id, &pool, dir);
        println!("CHECK id={id} comparisons={comparisons} words={count} checks={checks}");
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn diagonal() {
        let mut hits = BTreeSet::new();
        words([2; 10], &[([1; 10], 42)], &mut hits);
        assert!(hits.contains(&[42, 42]));
    }
}

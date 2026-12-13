//! Enumerate every minimum five-addition dictionary on fixture 4.
use std::collections::{BTreeMap, HashMap};
use std::fmt::Write;
mod exact;
#[path = "../smoothness_k3_unrestricted_20261211/sieve.rs"]
#[allow(dead_code)]
mod projection;
mod tree;
#[path = "../smoothness_k3_frontier_20261211/words.rs"]
mod words;
use std::collections::{BTreeSet, HashSet};
type V = [i32; 10];
fn add(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] + b[i])
}
fn neg(a: V) -> V {
    a.map(|x| -x)
}
fn h(v: V) -> i32 {
    let u = &v[..8];
    let a = u.iter().sum::<i32>();
    let b = u.iter().map(|x| x * x).sum::<i32>();
    let (r, j) = (v[8], v[9]);
    (2 * (a * a + b)
        + 6 * ((2 * a - u[0]) * r - (u[0] + u[6] + u[7]) * j)
        + 9 * (4 * r * r + 8 * j * j + 2 * r * j))
        / 9
}
fn file(s: &str) -> String {
    std::fs::read_to_string(format!(
        "../smoothness_k3_dictionary_20261211/records/{s}.tsv"
    ))
    .unwrap()
}
fn atoms(id: i32) -> Vec<V> {
    let mut a: Vec<V> = file("atoms")
        .lines()
        .map(|l| {
            l.split(',')
                .map(|f| f.parse().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap()
        })
        .collect();
    if id == 7 {
        let mut s = [0; 10];
        s[9] = 1;
        a.extend([s, neg(s)])
    }
    a
}
fn labels(id: i32) -> Vec<Vec<V>> {
    file(&format!("ties-{id}"))
        .lines()
        .skip(1)
        .map(|l| {
            l.split('\t')
                .last()
                .unwrap()
                .as_bytes()
                .chunks(10)
                .map(|c| std::array::from_fn(|i| (c[i] as char).to_digit(36).unwrap() as i32 - 18))
                .collect()
        })
        .collect()
}
fn pairs(a: &[V]) -> Vec<V> {
    let mut p = BTreeSet::new();
    for &x in a {
        for &y in a {
            let v = add(x, y);
            if v > [0; 10] {
                p.insert((h(v), v));
            }
        }
    }
    p.into_iter().map(|(_, v)| v).collect()
}

fn split(v: V, a: &[V]) -> (usize, usize) {
    for (i, &x) in a.iter().enumerate() {
        if let Some(j) = a.iter().position(|&y| y == add(v, neg(x))) {
            return (i, j);
        }
    }
    panic!("not a pair")
}
fn atom(i: usize) -> i32 {
    match i {
        272 => 1000,
        273 => -1000,
        _ => i as i32 + 1,
    }
}
fn csv(a: &[i32]) -> String {
    a.iter()
        .map(|x| x.to_string())
        .collect::<Vec<_>>()
        .join(",")
}
fn save(dir: &str, name: &str, data: String) {
    std::fs::write(format!("{dir}/{name}.tsv"), data).unwrap()
}
type Key = [usize; 5];
fn ids(d: &[usize]) -> String {
    if d.is_empty() {
        return "-".into();
    }
    csv(&d.iter().map(|&j| j as i32).collect::<Vec<_>>())
}
fn main() {
    let dir = std::env::args().nth(1).expect("output directory");
    let a = atoms(4);
    let l = labels(4);
    let p = pairs(&a)
        .into_iter()
        .filter(|&v| h(v) > 4 && h(v) <= 8)
        .collect::<Vec<_>>();
    assert_eq!((a.len(), l.len(), p.len()), (272, 808, 1657));
    let filters = projection::requirements(&a, &p, &l);
    println!("FILTER n={} rows={}", p.len(), filters.len());
    let keys = tree::enumerate(filters, p.len());
    let mut bytes = Vec::with_capacity(keys.len() * 10);
    for k in &keys {
        for &i in k {
            bytes.extend((i as u16).to_le_bytes())
        }
    }
    std::fs::write(format!("{dir}/projected.bin"), bytes).unwrap();
    let wins = exact::classify(&a, &p, &l, &keys, &dir);
    for (tag, &(score, key)) in [
        ("min", wins.first().unwrap()),
        ("max", wins.last().unwrap()),
    ] {
        println!("EXTREME {tag} score={score} key={key:?}");
        let out = format!("{dir}/{tag}");
        std::fs::create_dir_all(&out).unwrap();
        words::write(&out, 4, &key.map(|i| p[i]), &a, &l);
    }
}

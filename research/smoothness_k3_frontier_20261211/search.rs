//! Reproduce the lower-cap optima with the same input boundary as #7852.
use std::collections::{BTreeMap, HashMap};
use std::fmt::Write;
mod eight;
#[path = "../smoothness_k3_unrestricted_20261211/sieve.rs"]
#[allow(dead_code)]
mod projection;
mod six;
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
fn main() {
    let dir = std::env::args().nth(1).expect("output directory");
    let a = atoms(4);
    let p = pairs(&a);
    let l = labels(4);
    let pool = |cap| {
        p.iter()
            .copied()
            .filter(|&v| h(v) > 4 && h(v) <= cap)
            .collect::<Vec<_>>()
    };
    let six = six::classify(&a, &pool(6), &l, &dir);
    let eight = eight::construct(&a, &pool(8), &l);
    assert_eq!(six.len(), 2);
    for (name, cap, d) in [("h6", 6, &six[0]), ("h6b", 6, &six[1]), ("h8", 8, &eight)] {
        println!("TABLE {name}");
        let folder = format!("{dir}/{name}");
        std::fs::create_dir_all(&folder).unwrap();
        for id in [4, 5, 7, 8] {
            let dict = match id {
                4 => d.clone(),
                5 => vec![],
                7 | 8 => {
                    let atoms = atoms(id);
                    let selected = if id == 7 {
                        vec![(52, 245)]
                    } else {
                        vec![(180, 135), (194, 137)]
                    };
                    selected
                        .iter()
                        .map(|&(x, y)| add(atoms[x - 1], atoms[y - 1]))
                        .collect()
                }
                _ => unreachable!(),
            };
            assert!(dict.iter().all(|&x| h(x) <= cap));
            words::write(&folder, id, &dict, &atoms(id), &labels(id));
        }
    }
}

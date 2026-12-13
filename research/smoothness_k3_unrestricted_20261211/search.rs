//! Enumerate dictionaries after necessary projection tests, then test exact words.
mod sieve;
mod words;
use std::collections::{BTreeSet, HashSet};
use std::fmt::Write;
use words::Words;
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
fn save(name: &str, data: String) {
    let dir = std::env::args().nth(1).expect("output directory");
    std::fs::write(format!("{dir}/{name}.tsv"), data).unwrap()
}

fn emit(id: i32, d: &[V], a: &[V], l: &[Vec<V>]) {
    let mut data = String::from("slot\theight\tpair\tlabel\n");
    for (i, &x) in d.iter().enumerate() {
        let (u, v) = split(x, a);
        writeln!(
            data,
            "{}\t{}\t{},{}\t{}",
            1001 + i,
            h(x),
            atom(u),
            atom(v),
            csv(&x)
        )
        .unwrap();
    }
    save(&format!("gens-{id}"), data);
    let mut out = String::from("s\tx\ty\theight\ttie\tword\n");
    let mut hist = [0; 5];
    let mut repeats = 0;
    let mut mixed = 0;
    if !l.is_empty() {
        let words = Words::new(a, d.len());
        let input = file(&format!("ties-{id}"));
        for (r, line) in l.iter().zip(input.lines().skip(1)) {
            let (c, v, mut u) = words.hits(d, r).unwrap();
            let tie = r.iter().position(|&x| x == v).unwrap();
            let mut letters = vec![];
            for (i, e) in c.iter().enumerate() {
                for _ in 0..e.abs() {
                    letters.push((1001 + i as i32) * e.signum())
                }
            }
            let fields = line.split('\t').collect::<Vec<_>>();
            let mult = if fields[2] == "0" { 1 } else { 2 };
            hist[letters.len()] += mult;
            if c.iter().any(|x| x.abs() > 1) {
                repeats += mult
            }
            if c.iter().filter(|&&x| x != 0).count() > 1 {
                mixed += mult
            }
            for j in (0..4 - letters.len()).rev() {
                if u == [0; 10] {
                    break;
                }
                let i = a
                    .iter()
                    .position(|&x| words.balls[j].contains(&add(u, neg(x))))
                    .unwrap();
                letters.push(atom(i));
                u = add(u, neg(a[i]));
            }
            assert_eq!(u, [0; 10]);
            writeln!(out, "{}\t{tie}\t{}", fields[..4].join("\t"), csv(&letters)).unwrap();
        }
    }
    println!("WORDS id={id} by_new_count={hist:?} mixed={mixed} repeated={repeats}");
    save(&format!("lookup-{id}"), out)
}

fn main() {
    for id in [4, 5, 7, 8] {
        let a = atoms(id);
        let p = pairs(&a);
        let l = labels(id);
        println!(
            "MODEL id={id} atoms={} pairs={} orbits={}",
            a.len(),
            p.len(),
            l.len()
        );
        let mut best = vec![];
        if id == 4 {
            let filters = sieve::requirements(&a, &p, &l);
            for (cap, k) in [(16, 3), (10, 4)] {
                let n = p.partition_point(|&x| h(x) <= cap);
                let words = Words::new(&a, k);
                let mut records = vec![];
                sieve::filter(&filters, n, k, |path| {
                    let mut ids = path.to_vec();
                    ids.sort_unstable();
                    let d = ids.iter().map(|&i| p[i]).collect::<Vec<_>>();
                    let first = words.check(&d, &l);
                    if first == l.len() {
                        assert!(best.is_empty() && k == 4);
                        best = d
                    }
                    records.push((ids, first))
                });
                records.sort_unstable();
                // Both implementations enumerate the same lexicographically sorted
                // subsets. Only one exclusion index per dictionary is needed.
                let mut data = String::from("first_miss\n");
                for (_, i) in &records {
                    writeln!(data, "{i}").unwrap();
                }
                save(&format!("survivors-{k}"), data);
                println!(
                    "EXACT k={k} forms={} tested_rows={} winners={}",
                    words.forms.len(),
                    records
                        .iter()
                        .map(|(_, x)| (*x + 1).min(l.len()))
                        .sum::<usize>(),
                    records.iter().filter(|(_, x)| *x == l.len()).count()
                );
            }
        } else if !l.is_empty() {
            let words = Words::new(&a, 1);
            let mut count = std::collections::BTreeMap::new();
            for &v in &p {
                let z = count.entry(h(v)).or_insert((0, 0));
                z.0 += 1;
                if words.check(&[v], &l) == l.len() {
                    z.1 += 1;
                    if best.is_empty() {
                        best.push(v)
                    }
                }
            }
            println!("SINGLE id={id} total_and_wins={count:?}");
        }
        println!(
            "SOLUTION id={id} size={} cap={} indices={:?}",
            best.len(),
            best.iter().copied().map(h).max().unwrap_or(0),
            best.iter()
                .map(|v| p.iter().position(|x| x == v).unwrap())
                .collect::<Vec<_>>()
        );
        emit(id, &best, &a, &l);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn unit(i: usize, n: i32) -> V {
        let mut v = [0; 10];
        v[i] = n;
        v
    }
    #[test]
    fn repetitions_and_padding() {
        let a = [unit(0, 1), unit(0, -1)];
        let w = Words::new(&a, 1);
        for (target, least) in [(5, 1), (6, 2), (7, 3), (8, 4), (-8, -4)] {
            let (c, _, _) = w.hits(&[unit(0, 2)], &[unit(0, target)]).unwrap();
            assert_eq!(c[0], least);
        }
        assert!(w.hits(&[unit(0, 2)], &[unit(0, 9)]).is_none());
    }
    #[test]
    fn neither_generator_works_alone() {
        let a = [unit(0, 1), unit(0, -1), unit(1, 1), unit(1, -1)];
        let d = [unit(0, 2), unit(1, 2)];
        let v = add(unit(0, 4), unit(1, -4));
        let one = Words::new(&a, 1);
        assert!(d.iter().all(|&x| one.hits(&[x], &[v]).is_none()));
        let (c, _, _) = Words::new(&a, 2).hits(&d, &[unit(2, 1), v]).unwrap();
        assert_eq!(c, [2, -2, 0, 0]);
    }
    #[test]
    fn real_mixed_word_and_sign() {
        let a = atoms(4);
        let p = pairs(&a);
        let d = [p[365], p[1142], p[2342], p[2696]];
        let v = add(add(d[1], neg(d[3])), add(a[39], a[162]));
        assert_eq!(h(v), 42);
        let i = file("ties-4")
            .lines()
            .skip(1)
            .position(|l| l.starts_with("710\t990\t247\t"))
            .unwrap();
        let row = &labels(4)[i];
        assert!(row.contains(&v));
        let w = Words::new(&a, 4);
        for sign in [1, -1] {
            let r = row.iter().map(|x| x.map(|y| y * sign)).collect::<Vec<_>>();
            let (c, _, _) = w.hits(&d, &r).unwrap();
            assert_eq!(c.iter().map(|i| i.abs()).sum::<i32>(), 2);
            assert_eq!(c.iter().filter(|&&i| i != 0).count(), 2);
        }
    }
    #[test]
    fn pivot_partition_including_ties() {
        let mut found = vec![];
        sieve::filter(&[vec![0, 1], vec![1, 2], vec![0, 2]], 3, 2, |path| {
            let mut s = path.to_vec();
            s.sort_unstable();
            found.push(s)
        });
        found.sort_unstable();
        assert_eq!(found, vec![vec![0, 1], vec![0, 2], vec![1, 2]]);
    }
}

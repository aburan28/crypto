//! Independent finite verification. No code imports from the producer.
//! The data boundary is #7848's signed atoms and complete minimizing labels.
use std::collections::{BTreeMap, BTreeSet, HashSet};
type V = [i32; 10];
fn sum(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] + b[i])
}
fn inv(a: V) -> V {
    a.map(|i| -i)
}
fn nums(s: &str) -> Vec<i32> {
    s.split(',').map(|i| i.parse().unwrap()).collect()
}
fn file(path: &str) -> String {
    std::fs::read_to_string(format!("{path}.tsv")).unwrap()
}
fn parent(name: &str) -> String {
    file(&format!(
        "../smoothness_k3_dictionary_20261211/records/{name}"
    ))
}
fn local(name: &str) -> String {
    file(&format!("records/{name}"))
}

// Linear functional 9 <u, -> from the Gram matrix.
fn dual(u: V) -> V {
    let s = u[..8].iter().sum::<i32>();
    let r = u[8];
    let t = u[9];
    let mut w = [0; 10];
    for i in 0..8 {
        w[i] = 2 * (u[i] + s) + 6 * r
    }
    w[0] -= 3 * r;
    for i in [0, 6, 7] {
        w[i] -= 3 * t
    }
    w[8] = 3 * (2 * s - u[0]) + 36 * r + 9 * t;
    w[9] = -3 * (u[0] + u[6] + u[7]) + 72 * t + 9 * r;
    w
}
fn prod(w: V, x: V) -> i32 {
    w.into_iter().zip(x).map(|(a, b)| a * b).sum()
}
fn norm(x: V) -> i32 {
    let v = prod(dual(x), x);
    assert_eq!(v % 9, 0);
    v / 9
}

// Padded alphabets are symmetric. A four-letter word is a sum of two pairs.
fn pairs(a: &[V]) -> HashSet<V> {
    let mut out = HashSet::new();
    for &x in a {
        for &y in a {
            out.insert(sum(x, y));
        }
    }
    out
}
fn four(b: &HashSet<V>, row: &[V]) -> bool {
    row.iter()
        .any(|&v| b.iter().any(|&x| b.contains(&sum(v, x))))
}
fn signed(d: &[V]) -> Vec<V> {
    d.iter().flat_map(|&x| [x, inv(x)]).collect()
}
fn prove_nine(a: &[V], l: &[Vec<V>]) -> Vec<Vec<V>> {
    let base = pairs(a);
    let mut pool = base
        .iter()
        .copied()
        .filter(|&x| x > [0; 10] && norm(x) == 6)
        .collect::<Vec<_>>();
    pool.sort_unstable();
    assert_eq!(pool.len(), 128);
    let mut used = BTreeSet::new();
    let mut choices = vec![vec![]];
    for line in local("groups").lines().skip(1) {
        let (row, s) = line.split_once('\t').unwrap();
        let i = row.parse::<usize>().unwrap();
        let members = nums(s)
            .into_iter()
            .map(|n| usize::try_from(n).unwrap())
            .collect::<Vec<_>>();
        assert!(!members.is_empty());
        assert!(members.iter().all(|&j| j < pool.len() && used.insert(j)));
        let mut remaining = a.to_vec();
        for (j, &v) in pool.iter().enumerate() {
            if !members.contains(&j) {
                remaining.extend([v, inv(v)])
            }
        }
        let b = pairs(&remaining);
        assert!(!four(&b, &l[i]));
        println!(
            "DELETE orbit={i} removed={} keys={} labels={} hits=0",
            members.len(),
            b.len(),
            l[i].len()
        );
        choices = choices
            .iter()
            .flat_map(|d| {
                members.iter().map(move |&j| {
                    let mut z = d.clone();
                    z.push(j);
                    z
                })
            })
            .collect();
    }
    assert_eq!(choices.len(), 700);
    // Independent classification. Every exception uses a paid letter.
    // One new letter leaves three old ones. Two or more leave an arbitrary pair.
    let mut triples = HashSet::new();
    for &v in &base {
        for &x in a {
            triples.insert(sum(v, x));
        }
    }
    let mut winners = vec![];
    let mut tested = 0;
    for mut ids in choices {
        assert_eq!(ids.len(), 9);
        ids.sort();
        let d = ids.iter().map(|&j| pool[j]).collect::<Vec<_>>();
        let new = signed(&d);
        let two = pairs(&new);
        let mut all = base.clone();
        all.extend(&two);
        for &x in &new {
            for &y in a {
                all.insert(sum(x, y));
            }
        }
        if l.iter().all(|r| {
            tested += 1;
            r.iter().any(|&v| {
                new.iter().any(|&x| triples.contains(&sum(v, x)))
                    || two.iter().any(|&z| all.contains(&sum(v, z)))
            })
        }) {
            winners.push((ids, d))
        }
    }
    winners.sort();
    assert_eq!(winners.len(), 2);
    let data = local("optima");
    let mut lines = data.lines().skip(1);
    for (ids, _) in &winners {
        let (n, s) = lines.next().unwrap().split_once('\t').unwrap();
        assert_eq!(n, "56");
        assert_eq!(nums(s), ids.iter().map(|&i| i as i32).collect::<Vec<_>>());
    }
    assert!(lines.next().is_none());
    println!("PRODUCT dictionaries=700 tested_rows={tested} winners=2");
    winners.into_iter().map(|(_, d)| d).collect()
}
fn check(id: i32) {
    let mut orig = BTreeMap::new();
    for (i, line) in parent("atoms").lines().enumerate() {
        let v: V = nums(line).try_into().unwrap();
        assert_eq!(norm(v), 4);
        orig.insert(i as i32 + 1, v);
    }
    assert_eq!(orig.len(), 272);
    if id == 7 {
        let mut s = [0; 10];
        s[9] = 1;
        orig.insert(1000, s);
        orig.insert(-1000, inv(s));
    }
    let mut a = orig.values().copied().collect::<Vec<_>>();
    a.push([0; 10]);
    assert!(a.iter().all(|x| a.contains(&inv(*x))));
    let input = parent(&format!("ties-{id}"));
    let l = input
        .lines()
        .skip(1)
        .map(|line| {
            let field = line.rsplit('\t').next().unwrap();
            let (chunks, rest) = field.as_bytes().as_chunks::<10>();
            assert!(rest.is_empty() && !chunks.is_empty());
            chunks
                .iter()
                .map(|c| c.map(|x| (x as char).to_digit(36).unwrap() as i32 - 18))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let b = pairs(&a);
    assert!(b.iter().all(|&x| norm(x) > 4 || a.contains(&x)));
    if id != 5 {
        assert!(!four(&b, &l[0]));
        println!(
            "BLOCK id={id} through=4 orbit=0 keys={} labels={}",
            b.len(),
            l[0].len()
        );
    } else {
        assert!(l.is_empty())
    }
    let winners = if id == 4 { prove_nine(&a, &l) } else { vec![] };
    for (name, cap, index) in [("h6", 6, 0), ("h6b", 6, 1), ("h8", 8, 0)] {
        let mut letters = orig.clone();
        let mut d = vec![];
        for line in local(&format!("{name}/gens-{id}")).lines().skip(1) {
            let r = line.split('\t').collect::<Vec<_>>();
            let k = r[0].parse::<i32>().unwrap();
            assert_eq!(k, 1001 + d.len() as i32);
            let xy = nums(r[2]);
            assert_eq!(xy.len(), 2);
            let v = sum(orig[&xy[0]], orig[&xy[1]]);
            assert!(v > [0; 10] && norm(v) <= cap && !d.contains(&v));
            assert_eq!(norm(v).to_string(), r[1]);
            assert_eq!(nums(r[3]), v);
            letters.insert(k, v);
            letters.insert(-k, inv(v));
            d.push(v);
        }
        let (size, targets, forced) = match (id, cap) {
            (4, 6) => (9, 1614, 56),
            (4, 8) => (5, 1614, 48),
            (5, _) => (0, 0, 0),
            (7, _) => (1, 2, 0),
            (8, _) => (2, 116, 0),
            _ => unreachable!(),
        };
        assert_eq!(d.len(), size);
        if id == 4 && cap == 6 {
            assert_eq!(d, winners[index])
        }
        let single = d
            .iter()
            .map(|&v| {
                let mut old = a.clone();
                old.extend([v, inv(v)]);
                pairs(&old)
            })
            .collect::<Vec<_>>();
        let table = local(&format!("{name}/lookup-{id}"));
        let mut records = table.lines().skip(1);
        let mut points = 0;
        let mut mixed = 0;
        for (i, line) in input.lines().skip(1).enumerate() {
            let r = line.split('\t').collect::<Vec<_>>();
            let w = records.next().unwrap().split('\t').collect::<Vec<_>>();
            assert_eq!(r[..4], w[..4]);
            let weight = if r[2] == "0" { 1 } else { 2 };
            points += weight;
            let word = nums(w[5]);
            assert!(word.len() <= 4);
            let v = word.iter().fold([0; 10], |s, j| sum(s, letters[j]));
            assert_eq!(v, l[i][w[4].parse::<usize>().unwrap()]);
            assert_eq!(norm(v).to_string(), w[3]);
            let support = word
                .iter()
                .map(|x| x.abs())
                .filter(|&x| x > 1000)
                .collect::<BTreeSet<_>>();
            assert!((1..=2).contains(&support.len()));
            if support.len() == 2 {
                assert!(single.iter().all(|b| !four(b, &l[i])));
                mixed += weight;
            }
        }
        assert!(records.next().is_none());
        assert_eq!((points, mixed), (targets, forced));
        println!("CHECK {name} id={id} size={size} points={points} mixed={mixed}");
    }
}
fn main() {
    for i in [4, 5, 7, 8] {
        check(i)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn mixed_signs_and_repetition() {
        let mut x = [0; 10];
        x[0] = 1;
        let mut y = [0; 10];
        y[1] = 1;
        let mut q = [0; 10];
        q[0] = 2;
        q[1] = -2;
        let b = pairs(&[[0; 10], x, inv(x), y, inv(y)]);
        assert!(four(&b, &[q]));
        assert!(four(&b, &[inv(q)]));
        assert!(!four(&pairs(&[[0; 10], x, inv(x)]), &[q]));
    }
}

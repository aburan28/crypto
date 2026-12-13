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
fn clauses(a: &[V], p: &[V], targets: &[Vec<V>]) -> Vec<Vec<u64>> {
    let mut normals = BTreeSet::new();
    for t in targets {
        if t.len() != 1 {
            continue;
        }
        for &x in a {
            let w = dual(sum(t[0], x));
            let threshold = prod(w, t[0]);
            if a.iter().all(|&b| 4 * prod(w, b) <= threshold) {
                normals.insert((w, threshold));
            }
        }
    }
    let mut out = vec![];
    for (w, b) in normals {
        let mut mask = vec![0u64; p.len().div_ceil(64)];
        for (i, &x) in p.iter().enumerate() {
            if 4 * prod(w, x).abs() >= b {
                mask[i / 64] |= 1 << (i % 64)
            }
        }
        out.push(mask)
    }
    out.sort_unstable();
    out.dedup();
    out.sort_by_cached_key(|m| m.iter().map(|x| x.count_ones()).sum::<u32>());
    out
}

// Re-scan clauses directly for each prefix. Permit all pivot choices, even
// if they visit the same set in a different order. Deduplicate at the end.
fn enumerate(
    rows: &[Vec<u64>],
    prefix: &mut Vec<usize>,
    left: usize,
    out: &mut BTreeSet<Vec<usize>>,
) {
    let mut missing = rows
        .iter()
        .filter(|r| !prefix.iter().any(|&i| r[i / 64] >> (i % 64) & 1 == 1));
    let pivot = missing.next().expect("already covered before last slot");
    if left == 1 {
        let mut live = [0u64; 104];
        let m = &mut live[..pivot.len()];
        m.copy_from_slice(pivot);
        for r in missing {
            let mut any = 0;
            for (q, &s) in m.iter_mut().zip(r) {
                *q &= s;
                any |= *q
            }
            if any == 0 {
                return;
            }
        }
        for (j, &x) in m.iter().enumerate() {
            let mut bits = x;
            while bits != 0 {
                let mut hit = prefix.clone();
                hit.push(j * 64 + bits.trailing_zeros() as usize);
                hit.sort_unstable();
                out.insert(hit);
                bits &= bits - 1;
            }
        }
    } else {
        for (j, &x) in pivot.iter().enumerate() {
            let mut bits = x;
            while bits != 0 {
                prefix.push(j * 64 + bits.trailing_zeros() as usize);
                enumerate(rows, prefix, left - 1, out);
                prefix.pop();
                bits &= bits - 1;
            }
        }
    }
}

fn closures(a: &[V], d: &[V]) -> (Vec<V>, HashSet<V>) {
    let mut alphabet = a.to_vec();
    for &x in d {
        alphabet.extend([x, inv(x)])
    }
    let mut pairs = HashSet::new();
    for (i, &x) in alphabet.iter().enumerate() {
        for &y in &alphabet[i..] {
            pairs.insert(sum(x, y));
        }
    }
    (alphabet, pairs)
}
// A repaired word has a new letter. Pad with zeroes and put that letter
// in the first pair. The other three positions may be any letters.
fn hit(target: &[V], d: &[V], alphabet: &[V], pairs: &HashSet<V>) -> bool {
    for &v in target {
        for &x in d {
            for signed in [x, inv(x)] {
                let u = sum(v, signed);
                if alphabet.iter().any(|&y| pairs.contains(&sum(u, y))) {
                    return true;
                }
            }
        }
    }
    false
}
fn verify_bound(k: usize, a: &[V], p: &[V], l: &[Vec<V>], solution: &[V]) {
    let rows = clauses(a, p, l);
    let mut survivors = BTreeSet::new();
    enumerate(&rows, &mut vec![], k, &mut survivors);
    let mut rejected = 0;
    let mut wins = 0;
    let certificate = local(&format!("survivors-{k}"));
    let mut misses = certificate.lines().skip(1);
    for idx in survivors {
        let miss = misses.next().expect("missing exclusion");
        assert_eq!(idx.len(), k);
        let d = idx.iter().map(|&i| p[i]).collect::<Vec<_>>();
        let i = miss.parse::<usize>().unwrap();
        if i == l.len() {
            assert_eq!(solution, d);
            wins += 1;
            continue;
        }
        let (alphabet, pairs) = closures(a, &d);
        assert!(!hit(&l[i], &d, &alphabet, &pairs));
        rejected += 1;
    }
    assert!(misses.next().is_none());
    assert_eq!(wins, k - 3);
    println!(
        "VERIFIED k={k} clauses={} rejected={rejected} winners={wins}",
        rows.len()
    );
}
fn verify(id: i32, size: usize, cap: i32, count: usize) {
    let mut table = BTreeMap::new();
    for (i, line) in parent("atoms").lines().enumerate() {
        let v: V = nums(line).try_into().unwrap();
        assert_eq!(norm(v), 4);
        table.insert(1 + i as i32, v);
    }
    assert_eq!(table.len(), 272);
    if id == 7 {
        let mut s = [0; 10];
        s[9] = 1;
        table.insert(1000, s);
        table.insert(-1000, inv(s));
    }
    let mut a = table.values().copied().collect::<Vec<_>>();
    a.push([0; 10]);
    assert!(a.iter().all(|&x| a.contains(&inv(x))));
    let mut pool = BTreeSet::new();
    for (i, &x) in a[..a.len() - 1].iter().enumerate() {
        for &y in &a[..=i] {
            let z = sum(x, y);
            if z != [0; 10] {
                pool.insert((norm(z), z.max(inv(z))));
            }
        }
    }
    let p = pool.into_iter().map(|(_, v)| v).collect::<Vec<_>>();
    let mut d = vec![];
    for line in local(&format!("gens-{id}")).lines().skip(1) {
        let row = line.split('\t').collect::<Vec<_>>();
        let slot = row[0].parse::<i32>().unwrap();
        assert_eq!(slot, 1001 + d.len() as i32);
        let xy = nums(row[2]);
        assert_eq!(xy.len(), 2);
        assert!(xy.iter().all(|x| x.abs() <= 1000));
        let x = sum(table[&xy[0]], table[&xy[1]]);
        assert_eq!(nums(row[3]), x);
        assert!(p.contains(&x));
        assert_eq!(norm(x).to_string(), row[1]);
        table.insert(slot, x);
        table.insert(-slot, inv(x));
        d.push(x)
    }
    assert_eq!(d.len(), size);
    assert_eq!(d.iter().copied().map(norm).max().unwrap_or(0), cap);
    let input = parent(&format!("ties-{id}"));
    let lookup = local(&format!("lookup-{id}"));
    let mut outputs = lookup.lines().skip(1);
    let mut l = vec![];
    let mut points = 0;
    let mut need_mixed = 0;
    let single = d.iter().map(|&x| closures(&a, &[x])).collect::<Vec<_>>();
    for line in input.lines().skip(1) {
        let r = line.split('\t').collect::<Vec<_>>();
        let w = outputs.next().unwrap().split('\t').collect::<Vec<_>>();
        assert_eq!(r[..4], w[..4]);
        let mult = if w[2] == "0" { 1 } else { 2 };
        points += mult;
        let t = r[4].as_bytes().as_chunks::<10>();
        assert!(t.1.is_empty());
        let labels =
            t.0.iter()
                .map(|b| b.map(|c| (c as char).to_digit(36).unwrap() as i32 - 18))
                .collect::<Vec<_>>();
        let letters = nums(w[5]);
        assert!(letters.len() <= 4 && letters.iter().any(|i| i.abs() > 1000));
        let v = letters.iter().fold([0; 10], |v, i| sum(v, table[i]));
        assert_eq!(v, labels[w[4].parse::<usize>().unwrap()]);
        assert_eq!(norm(v).to_string(), w[3]);
        if letters.iter().filter(|i| i.abs() > 1000).count() > 1 {
            assert!(single
                .iter()
                .zip(&d)
                .all(|((b, pairs), &x)| !hit(&labels, &[x], b, pairs)));
            need_mixed += mult;
        }
        l.push(labels)
    }
    assert!(outputs.next().is_none());
    assert_eq!(count, points);
    println!("VERIFIED id={id} size={size} cap={cap} points={points} forced_mixed={need_mixed}");
    match id {
        4 => {
            verify_bound(3, &a, &p, &l, &d);
            let n = p.partition_point(|&x| norm(x) <= 10);
            verify_bound(4, &a, &p[..n], &l, &d);
        }
        5 => assert!(l.is_empty()),
        _ => {
            assert!(!l.is_empty());
            let mut wins = BTreeMap::new();
            for &x in &p {
                let (alphabet, pairs) = closures(&a, &[x]);
                if l.iter().all(|r| hit(r, &[x], &alphabet, &pairs)) {
                    *wins.entry(norm(x)).or_insert(0) += 1
                }
            }
            assert_eq!(wins.keys().next(), Some(&cap));
            println!("SINGLE id={id} wins={wins:?}");
        }
    }
}
fn main() {
    verify(4, 4, 10, 1614);
    verify(5, 0, 0, 0);
    verify(7, 1, 6, 2);
    verify(8, 1, 12, 116);
}

//! Independent signed-triple census. Only the original atoms come from #7848.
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

type Word = BTreeMap<i32, (V, i32)>;
fn alphabet(id: usize) -> (Word, Vec<(i32, V)>) {
    let mut orig = Word::new();
    for (i, line) in parent("atoms").lines().enumerate() {
        let v: V = nums(line).try_into().unwrap();
        assert_eq!(norm(v), 4);
        orig.insert(i as i32 + 1, (v, 0));
    }
    assert_eq!(orig.len(), 272);
    for j in 1..=272 {
        assert_eq!(orig[&(273 - j)].0, inv(orig[&j].0))
    }
    if id == 7 {
        let mut v = [0; 10];
        v[9] = 1;
        orig.insert(1000, (v, 0));
        orig.insert(-1000, (inv(v), 0));
    }
    let old = orig.values().map(|r| r.0).collect::<HashSet<_>>();
    let mut p = BTreeSet::new();
    for &x in &old {
        for &y in &old {
            let z = sum(x, y);
            if z != [0; 10] && !old.contains(&z) {
                p.insert((norm(z), z.max(inv(z))));
            }
        }
    }
    let pool = Vec::from_iter(p);
    assert_eq!(pool[0].0, 6);
    for (i, &(h, v)) in pool.iter().enumerate() {
        let j = i as i32 + 1001;
        orig.insert(j, (v, h));
        orig.insert(-j, (inv(v), h));
    }
    (orig, pool)
}
fn check_catalog(id: usize, dir: &str, word: &Word) {
    let mut seen = BTreeSet::new();
    let cap = if id == 5 { 0 } else { 8 };
    for line in file(&format!("{dir}/catalog-{id}")).lines().skip(1) {
        let r = line.split('\t').collect::<Vec<_>>();
        let j = r[0].parse::<i32>().unwrap();
        let (x, c) = word[&j];
        assert!(j > 0 && c <= cap && seen.insert(j));
        assert_eq!(x.as_slice(), nums(r[4]));
        assert_eq!(c.to_string(), r[1]);
        assert_eq!(norm(x).to_string(), r[2]);
        if c > 0 {
            let a = nums(r[3]);
            assert!(a.len() == 2 && a.iter().all(|i| i.abs() <= 1000));
            assert_eq!(sum(word[&a[0]].0, word[&a[1]].0), x);
        }
    }
    assert_eq!(
        seen.len(),
        word.iter()
            .filter(|(j, (_, h))| **j > 0 && *h <= cap)
            .count()
    );
}
fn scan(letters: &Word, targets: &mut std::collections::HashMap<V, i32>) -> usize {
    let mut a = letters
        .values()
        .copied()
        .filter(|t| t.1 <= 6)
        .collect::<Vec<_>>();
    a.push(([0; 10], 0));
    let mut total = 0;
    for (i, &(x, hx)) in a.iter().enumerate() {
        for (j, &(y, hy)) in a[..=i].iter().enumerate() {
            let z = sum(x, y);
            for &(q, hq) in &a[..=j] {
                total += 1;
                if let Some(c) = targets.get_mut(&sum(z, q)) {
                    *c = (*c).min(hx.max(hy).max(hq));
                }
            }
        }
    }
    total
}
fn verify(id: usize, dir: &str, small: bool) {
    let (letters, pool) = alphabet(id);
    if !small {
        check_catalog(id, dir, &letters)
    }
    let ties = file(&format!("{dir}/ties-{id}"));
    let lookup = file(&format!("{dir}/lookup-{id}"));
    let mut targets = std::collections::HashMap::new();
    let rows = ties
        .lines()
        .skip(1)
        .map(|line| {
            let fields = line.split('\t').collect::<Vec<_>>();
            let r = fields[5]
                .split(';')
                .map(|s| {
                    let v: V = nums(s).try_into().unwrap();
                    assert_eq!(norm(v).to_string(), fields[3]);
                    targets.insert(v, 99);
                    v
                })
                .collect::<Vec<_>>();
            assert!(r.windows(2).all(|w| w[0] < w[1]));
            (fields, r)
        })
        .collect::<Vec<_>>();
    let trials = if rows.is_empty() {
        0
    } else {
        scan(&letters, &mut targets)
    };
    let mut old = letters
        .values()
        .filter(|x| x.1 == 0)
        .map(|x| x.0)
        .collect::<Vec<_>>();
    old.push([0; 10]);
    let mut pairs = HashSet::new();
    for &x in &old {
        for &y in &old {
            pairs.insert(sum(x, y));
        }
    }
    let mut baseline = [0; 2];
    let mut fails = [0; 2];
    let mut mixed = 0;
    let mut first_only = 0;
    let mut seen = BTreeSet::new();
    let mut solutions = lookup.lines().skip(1);
    for (r, t) in rows {
        let w = solutions.next().unwrap().split('\t').collect::<Vec<_>>();
        assert_eq!(r[..5], w[..5]);
        let key: [u64; 3] = std::array::from_fn(|j| r[j].parse().unwrap());
        assert!(seen.insert(key));
        let mult = if key[2] == 0 { 1 } else { 2 };
        let k = r[4].parse::<usize>().unwrap() - 4;
        baseline[k] += mult;
        assert!(t.iter().all(|v| targets[v] > 0));
        let four = t
            .iter()
            .any(|&v| pairs.iter().any(|&x| pairs.contains(&sum(v, x))));
        assert_eq!(four, k == 0);
        let six = t.iter().any(|v| targets[v] == 6);
        if !six {
            fails[k] += mult
        }
        if six && t.iter().any(|v| targets[v] > 6) {
            mixed += mult
        }
        if six && targets[&t[0]] > 6 {
            first_only += mult
        }
        let cap = if six { 6 } else { 8 };
        assert_eq!(w[5], cap.to_string());
        let ids = nums(w[7]);
        assert!((1..=3).contains(&ids.len()));
        let mut v = [0; 10];
        let mut spent = 0;
        for i in ids {
            let (x, h) = letters[&i];
            v = sum(v, x);
            spent = spent.max(h)
        }
        assert_eq!(spent, cap);
        assert_eq!(v, t[w[6].parse::<usize>().unwrap()]);
    }
    assert!(solutions.next().is_none());
    if small {
        if id != 5 {
            assert!(fails.iter().all(|&x| x > 0));
        }
    } else {
        for line in file(&format!("{dir}/counts-{id}")).lines().skip(1) {
            let n = line
                .split('\t')
                .map(|x| x.parse::<usize>().unwrap())
                .collect::<Vec<_>>();
            let count = pool.iter().filter(|t| t.0 <= n[0] as i32).count();
            assert_eq!(n[1], count);
            assert_eq!(n[2], old.len() + 2 * count);
            let expected = if n[0] < 6 {
                baseline
            } else if n[0] < 8 {
                fails
            } else {
                [0, 0]
            };
            assert_eq!(n[3..5], expected);
        }
    }
    println!("CHECK id={id} triples={trials} unique_labels={} baseline={baseline:?} remaining_at_six={fails:?} ties_disagree={mixed} first_misses={first_only}",targets.len());
}
fn main() {
    let arg = std::env::args().nth(1).unwrap();
    let small = arg == "--examples";
    for id in [4, 5, 7, 8] {
        verify(id, if small { "examples" } else { &arg }, small)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn padding_and_repeats() {
        let mut x = [0; 10];
        x[0] = 1;
        let letters = BTreeMap::from([(1, (x, 0)), (1001, (sum(x, x), 6))]);
        let mut targets = [0, 1, 3, 4, 5, 6, 7]
            .map(|i| (x.map(|v| v * i), 99))
            .into_iter()
            .collect();
        assert_eq!(scan(&letters, &mut targets), 10);
        for (v, h) in targets {
            assert_eq!(
                h,
                match v[0] {
                    0..=3 => 0,
                    4..=6 => 6,
                    _ => 99,
                }
            );
        }
    }
}

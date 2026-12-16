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

type Key = [usize; 5];
fn bits(r: &[u64]) -> impl Iterator<Item = usize> + '_ {
    r.iter().enumerate().flat_map(|(j, &x)| {
        let mut m = x;
        std::iter::from_fn(move || {
            if m == 0 {
                None
            } else {
                let i = 64 * j + m.trailing_zeros() as usize;
                m &= m - 1;
                Some(i)
            }
        })
    })
}
fn fill(key: &mut Key, used: usize, start: usize, n: usize, out: &mut Vec<Key>) {
    if used == 5 {
        let mut d = *key;
        d.sort_unstable();
        out.push(d);
        return;
    }
    for i in start..n {
        if key[..used].contains(&i) {
            continue;
        }
        key[used] = i;
        fill(key, used + 1, i + 1, n, out);
    }
}
// Overlapping paths are intentional. Each prefix retains the indices of
// all unhit clauses. Sort and deduplicate complete keys only at the end.
fn branch(
    rows: &[Vec<u64>],
    left: &[usize],
    key: &mut Key,
    used: usize,
    n: usize,
    out: &mut Vec<Key>,
) {
    if left.is_empty() {
        fill(key, used, 0, n, out);
        return;
    }
    let pivot = &rows[left[0]];
    let mut next = Vec::with_capacity(left.len());
    for i in bits(pivot) {
        key[used] = i;
        let hits = |j: usize| rows[j][i / 64] >> (i % 64) & 1 == 1;
        if used == 3 {
            let mut last = [!0u64; 26];
            let mut constrained = false;
            for &j in left {
                if hits(j) {
                    continue;
                }
                constrained = true;
                let mut any = 0;
                for (a, &x) in last.iter_mut().zip(&rows[j]) {
                    *a &= x;
                    any |= *a
                }
                if any == 0 {
                    break;
                }
            }
            if !constrained {
                fill(key, 4, 0, n, out)
            } else {
                for j in bits(&last[..n.div_ceil(64)]) {
                    key[4] = j;
                    let mut d = *key;
                    d.sort_unstable();
                    out.push(d)
                }
            }
        } else {
            next.clear();
            next.extend(left.iter().copied().filter(|&j| !hits(j)));
            branch(rows, &next, key, used + 1, n, out)
        }
    }
}
fn candidates(rows: &[Vec<u64>], n: usize) -> Vec<Key> {
    let mut out = vec![];
    std::thread::scope(|s| {
        let jobs = (0..4)
            .map(|thread| {
                s.spawn(move || {
                    let mut chunk = vec![];
                    for i in bits(&rows[0]).skip(thread).step_by(4) {
                        let mut key = [0; 5];
                        key[0] = i;
                        let left = (0..rows.len())
                            .filter(|&j| rows[j][i / 64] >> (i % 64) & 1 == 0)
                            .collect::<Vec<_>>();
                        branch(rows, &left, &mut key, 1, n, &mut chunk);
                    }
                    chunk
                })
            })
            .collect::<Vec<_>>();
        for job in jobs {
            out.extend(job.join().unwrap());
        }
    });
    let raw = out.len();
    out.sort_unstable();
    out.dedup();
    assert!(out.iter().all(|d| d.windows(2).all(|w| w[0] < w[1])));
    println!(
        "CLAUSES count={} paths={raw} distinct={}",
        rows.len(),
        out.len()
    );
    out
}
fn inputs() -> (Vec<V>, Vec<V>, Vec<Vec<V>>) {
    let mut a = parent("atoms")
        .lines()
        .map(|l| nums(l).try_into().unwrap())
        .collect::<Vec<V>>();
    assert!(a.iter().all(|&x| norm(x) == 4 && a.contains(&inv(x))));
    let mut pool = BTreeSet::new();
    for (i, &x) in a.iter().enumerate() {
        for &y in &a[..=i] {
            let z = sum(x, y);
            if norm(z) <= 8 && z != [0; 10] && !a.contains(&z) {
                pool.insert((norm(z), z.max(inv(z))));
            }
        }
    }
    let p = pool.into_iter().map(|(_, x)| x).collect::<Vec<_>>();
    a.push([0; 10]);
    let l = parent("ties-4")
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
    assert_eq!((a.len(), p.len(), l.len()), (273, 1657, 808));
    (a, p, l)
}
fn projection(a: &[V], p: &[V], l: &[Vec<V>], dir: &str) -> Vec<Key> {
    let rows = clauses(a, p, l);
    let keys = candidates(&rows, p.len());
    let mut bytes = vec![];
    for key in &keys {
        for &i in key {
            bytes.extend(u16::try_from(i).unwrap().to_le_bytes());
        }
    }
    std::fs::write(format!("{dir}/projected.bin"), bytes).unwrap();
    keys
}
fn pairs(a: &[V]) -> HashSet<V> {
    let mut set = HashSet::new();
    for (i, &x) in a.iter().enumerate() {
        for &y in &a[i..] {
            set.insert(sum(x, y));
        }
    }
    set
}
struct Test {
    singles: Vec<Vec<u8>>,
    atoms: HashSet<V>,
    old: HashSet<V>,
}
impl Test {
    fn new(a: &[V], p: &[V], l: &[Vec<V>]) -> Self {
        let old = pairs(a);
        let atoms = a.iter().copied().collect::<HashSet<_>>();
        let mut three = HashSet::new();
        for &v in &old {
            for &x in a {
                three.insert(sum(v, x));
            }
        }
        let singles = p
            .iter()
            .map(|&x| {
                let mut table = vec![];
                for r in l {
                    let one = r
                        .iter()
                        .any(|&v| [x, inv(x)].iter().any(|&y| three.contains(&sum(v, y))));
                    let repeats = || {
                        r.iter().any(|&v| {
                            [x, inv(x)].iter().any(|&y| {
                                let two = sum(v, sum(y, y));
                                let t = sum(two, y);
                                old.contains(&two) || atoms.contains(&t) || sum(t, y) == [0; 10]
                            })
                        })
                    };
                    table.push(if one {
                        1
                    } else if repeats() {
                        2
                    } else {
                        0
                    })
                }
                table
            })
            .collect();
        Self {
            old,
            atoms,
            singles,
        }
    }
    // An unsolved row must use at least two paid letters. Pick any two,
    // allowing the remaining pair to be old, new, or mixed.
    fn visit(&self, p: &[V], l: &[Vec<V>], d: &Key) -> (usize, Vec<usize>, Vec<usize>) {
        let letters = d
            .iter()
            .flat_map(|&i| [p[i], inv(p[i])])
            .collect::<Vec<_>>();
        let paid = pairs(&letters);
        let mut mixed = vec![];
        let mut repeated = vec![];
        for (i, r) in l.iter().enumerate() {
            let mut best = 3;
            for &j in d {
                let n = self.singles[j][i];
                if n > 0 {
                    best = best.min(n)
                }
            }
            if best == 1 {
                continue;
            }
            if best == 2 {
                repeated.push(i);
                continue;
            }
            if !r.iter().any(|&x| {
                paid.iter().any(|&y| {
                    let z = sum(x, y);
                    self.old.contains(&z)
                        || paid.contains(&z)
                        || letters.iter().any(|&t| self.atoms.contains(&sum(z, t)))
                })
            }) {
                return (i, vec![], vec![]);
            }
            mixed.push(i)
        }
        (l.len(), mixed, repeated)
    }
}
fn as_list(s: &str) -> Vec<usize> {
    if s == "-" {
        vec![]
    } else {
        nums(s)
            .into_iter()
            .map(|j| usize::try_from(j).unwrap())
            .collect()
    }
}
fn verify(a: &[V], p: &[V], l: &[Vec<V>], keys: &[Key]) -> Vec<(usize, Key)> {
    let test = Test::new(a, p, l);
    let weights = parent("ties-4")
        .lines()
        .skip(1)
        .map(|r| {
            if r.split('\t').nth(2) == Some("0") {
                1usize
            } else {
                2
            }
        })
        .collect::<Vec<_>>();
    let weight = |s: &[usize]| s.iter().map(|&i| weights[i]).sum::<usize>();
    let mut outcomes = vec![];
    std::thread::scope(|s| {
        let t = &test;
        let jobs = keys
            .chunks(keys.len().div_ceil(4))
            .map(|chunk| {
                s.spawn(move || {
                    chunk
                        .iter()
                        .map(|key| t.visit(p, l, key))
                        .collect::<Vec<_>>()
                })
            })
            .collect::<Vec<_>>();
        for j in jobs {
            outcomes.extend(j.join().unwrap())
        }
    });
    let text = local("winners");
    let mut submitted = text.lines().skip(1);
    let mut stats = vec![(0usize, 0usize); l.len()];
    let mut freq = BTreeMap::new();
    let mut histogram = BTreeMap::new();
    let mut winners = vec![];
    for (d, (i, m, r)) in keys.iter().zip(&outcomes) {
        if *i < l.len() {
            stats[*i].0 += 1;
            continue;
        }
        for &j in d {
            *freq.entry(j).or_insert(0usize) += 1
        }
        for &j in m {
            stats[j].1 += 1
        }
        let f = submitted.next().unwrap().split('\t').collect::<Vec<_>>();
        assert_eq!(as_list(f[0]), *d);
        assert_eq!(as_list(f[3]), *m);
        assert_eq!(as_list(f[4]), *r);
        let cost = weight(m);
        assert_eq!(cost.to_string(), f[1]);
        assert_eq!(weight(r).to_string(), f[2]);
        *histogram.entry((cost, weight(r))).or_insert(0usize) += 1;
        winners.push((cost, *d));
    }
    assert!(submitted.next().is_none());
    let orbits = local("orbits");
    assert_eq!(orbits.lines().count(), l.len() + 1);
    for (i, line) in orbits.lines().skip(1).enumerate() {
        let (miss, mixed) = stats[i];
        assert_eq!(line, format!("{i}\t{miss}\t{mixed}"));
    }
    let gens = local("generators");
    assert_eq!(gens.lines().count(), freq.len() + 1);
    for ((&i, &n), line) in freq.iter().zip(gens.lines().skip(1)) {
        let f = line.split('\t').collect::<Vec<_>>();
        assert_eq!(f[0], i.to_string());
        assert_eq!(f[1], n.to_string());
        assert_eq!(f[2], norm(p[i]).to_string());
        assert_eq!(nums(f[3]), p[i]);
    }
    assert!(stats.iter().all(|&(_, x)| x < winners.len()));
    assert!(freq.values().all(|&x| x < winners.len()));
    println!(
        "CHECK winners={} active={} union_mixed={} hist={histogram:?}",
        winners.len(),
        freq.len(),
        stats.iter().filter(|x| x.1 != 0).count()
    );
    winners.sort_unstable();
    winners
}
fn lookup(tag: &str, id: (usize, Key), a: &[V], p: &[V], l: &[Vec<V>]) {
    let (cost, d) = id;
    let mut letter = BTreeMap::new();
    for (i, &x) in a.iter().take(272).enumerate() {
        letter.insert(i as i32 + 1, x);
    }
    let gens = local(&format!("{tag}/gens-4"));
    assert_eq!(gens.lines().count(), 6);
    for (j, line) in gens.lines().skip(1).enumerate() {
        let f = line.split('\t').collect::<Vec<_>>();
        let k = 1001 + j as i32;
        assert_eq!(f[0], k.to_string());
        let xy = nums(f[2]);
        assert_eq!(xy.len(), 2);
        assert!(xy.iter().all(|&i| (1..=272).contains(&i)));
        let x = sum(letter[&xy[0]], letter[&xy[1]]);
        assert_eq!(x, p[d[j]]);
        assert_eq!(nums(f[3]), x);
        assert_eq!(f[1], norm(x).to_string());
        letter.insert(k, x);
        letter.insert(-k, inv(x));
    }
    let input = parent("ties-4");
    let output = local(&format!("{tag}/lookup-4"));
    assert_eq!(output.lines().count(), input.lines().count());
    let mut mixed = 0;
    let mut total = 0;
    for (i, (target, word)) in input
        .lines()
        .skip(1)
        .zip(output.lines().skip(1))
        .enumerate()
    {
        let r = target.split('\t').collect::<Vec<_>>();
        let w = word.split('\t').collect::<Vec<_>>();
        assert_eq!(r[..4], w[..4]);
        let letters = nums(w[5]);
        assert!(letters.len() <= 4);
        let x = letters.iter().fold([0; 10], |v, k| sum(v, letter[k]));
        assert_eq!(norm(x).to_string(), r[3]);
        assert_eq!(x, l[i][w[4].parse::<usize>().unwrap()]);
        let n = if w[2] == "0" { 1 } else { 2 };
        total += n;
        let distinct = letters
            .iter()
            .map(|x| x.abs())
            .filter(|&x| x > 1000)
            .collect::<BTreeSet<_>>();
        if distinct.len() >= 2 {
            mixed += n
        }
    }
    assert_eq!(total, 1614);
    assert_eq!(cost, mixed);
    println!("TABLE {tag} dictionary={d:?} mixed={mixed} signed={total}");
}
fn main() {
    let dir = std::env::args().nth(1).expect("output directory");
    let (a, p, l) = inputs();
    let keys = projection(&a, &p, &l, &dir);
    let w = verify(&a, &p, &l, &keys);
    lookup("min", w[0], &a, &p, &l);
    lookup("max", *w.last().unwrap(), &a, &p, &l)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn overlap_and_early_cover() {
        let out = candidates(&[vec![3], vec![13]], 8);
        assert_eq!(
            out.len(),
            (0u64..256)
                .filter(|x| x.count_ones() == 5 && x & 3 != 0 && x & 13 != 0)
                .count()
        );
    }
    #[test]
    fn repeated_single_vs_mixed() {
        let e = |i: usize, n: i32| {
            let mut x = [0; 10];
            x[i] = n;
            x
        };
        let a = [e(0, 1), e(0, -1), e(1, 1), e(1, -1), [0; 10]];
        let p = [e(0, 2), e(1, 2), e(2, 2), e(3, 2), e(4, 2)];
        let l = vec![
            vec![e(0, 5)],
            vec![e(0, 7)],
            vec![sum(e(0, 4), e(1, -4))],
            vec![e(0, 9)],
        ];
        let t = Test::new(&a, &p, &l);
        let key = [0, 1, 2, 3, 4];
        assert_eq!(t.visit(&p, &l[..3], &key), (3, vec![2], vec![1]));
        assert_eq!(t.visit(&p, &l, &key).0, 3);
    }
    #[test]
    #[should_panic]
    fn wrong_dictionary_fails() {
        let (a, p, l) = inputs();
        lookup("min", (16, [0, 125, 277, 552, 1099]), &a, &p, &l);
    }
}

//! Project words to height-16 sign classes. A loop denotes a singleton.
use std::collections::HashSet;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;
mod cover;
mod improve;
type Edge = [usize; 2];
struct Orbit {
    w: usize,
    len: usize,
    kinds: usize,
    edges: Vec<Edge>,
    vertices: Vec<usize>,
}
fn reduce(words: &str, first: usize) -> (usize, Vec<Edge>) {
    let mut kinds = 0;
    let mut edges = vec![];
    let mut units = BTreeSet::new();
    for s in words.split(';') {
        let (i, j) = s.split_once(',').unwrap();
        let mut e = [i, j].map(|n| n.parse::<i32>().unwrap().unsigned_abs() as usize);
        e.sort_unstable();
        let [i, j] = e;
        assert!(j >= first);
        if i < first || i == j {
            kinds |= if i < first { 1 } else { 2 };
            units.insert(j);
        } else {
            kinds |= 4;
            edges.push(e);
        }
    }
    edges.retain(|[i, j]| !units.contains(i) && !units.contains(j));
    edges.extend(units.into_iter().map(|v| [v, v]));
    edges.sort_unstable();
    edges.dedup();
    (kinds, edges)
}
fn hit(e: Edge, x: usize) -> bool {
    e.contains(&x)
}
// Enumerate the minimal transversals of size at most two.
fn blockers(edges: &[Edge]) -> (BTreeSet<usize>, BTreeSet<Edge>) {
    let mut singles = BTreeSet::new();
    let mut pairs = BTreeSet::new();
    for x in edges[0] {
        if let Some(e) = edges.iter().find(|&&e| !hit(e, x)) {
            for &y in e {
                if edges.iter().all(|&f| hit(f, x) || hit(f, y)) {
                    pairs.insert([x.min(y), x.max(y)]);
                }
            }
        } else {
            singles.insert(x);
        }
    }
    pairs.retain(|[x, y]| !singles.contains(x) && !singles.contains(y));
    (singles, pairs)
}
fn profile(dir: &str, id: usize, rows: &[Orbit], pool: std::ops::RangeInclusive<usize>) {
    let mut freq = vec![[0usize; 2]; pool.end() + 1];
    let mut corrections = BTreeMap::<Edge, [usize; 2]>::new();
    let mut modes = BTreeMap::new();
    let mut support = String::from("row\tkinds\tminimal\n");
    let mut arity = [0; 2];
    for (i, r) in rows.iter().enumerate() {
        *modes.entry((r.len, r.kinds)).or_insert(0usize) += r.w;
        for &j in &r.vertices {
            freq[j][0] += r.w;
        }
        let (single, pairs) = blockers(&r.edges);
        for &j in &single {
            freq[j][1] += r.w;
        }
        if single.len() == 2 {
            corrections
                .entry([*single.first().unwrap(), *single.last().unwrap()])
                .or_default()[0] += r.w;
        }
        for e in pairs {
            corrections.entry(e).or_default()[1] += r.w;
        }
        write!(support, "{}\t{}\t", i + 1, r.kinds).unwrap();
        for (k, &[x, y]) in r.edges.iter().enumerate() {
            arity[usize::from(x != y)] += 1;
            if k > 0 {
                support.push(';');
            }
            write!(support, "{x}").unwrap();
            if x != y {
                write!(support, ",{y}").unwrap();
            }
        }
        support.push('\n');
    }
    std::fs::write(format!("{dir}/support-{id}.tsv"), support).unwrap();
    let mut text = String::from("old\tmask\tpoints\n");
    for ((l, k), n) in modes {
        writeln!(text, "{l}\t{k}\t{n}").unwrap();
    }
    std::fs::write(format!("{dir}/modes-{id}.tsv"), text).unwrap();
    let mut text = String::from("slot\tincidence\tlost\n");
    let mut dist = BTreeMap::new();
    for i in pool.clone() {
        let [f, n] = freq[i];
        writeln!(text, "{i}\t{f}\t{n}").unwrap();
        *dist.entry(n).or_insert(0usize) += 1;
    }
    std::fs::write(format!("{dir}/single-{id}.tsv"), text).unwrap();
    let mut joint = BTreeMap::new();
    for (&x, &m) in &dist {
        for (&y, &n) in dist.range(x..) {
            *joint.entry(x + y).or_insert(0usize) += if x == y { m * (m - 1) / 2 } else { m * n };
        }
    }
    let mut text = String::from("a\tb\toverlap\tnew\tlost\n");
    for ([x, y], [a, b]) in corrections {
        let raw = freq[x][1] + freq[y][1];
        let real = raw - a + b;
        *joint.get_mut(&raw).unwrap() -= 1;
        *joint.entry(real).or_default() += 1;
        writeln!(text, "{x}\t{y}\t{a}\t{b}\t{real}").unwrap();
    }
    joint.retain(|_, n| *n > 0);
    std::fs::write(format!("{dir}/changes-{id}.tsv"), text).unwrap();
    let mut text = String::from("deleted\tlost\tchoices\n");
    for (i, h) in [(1, dist), (2, joint)] {
        for (lost, n) in h {
            writeln!(text, "{i}\t{lost}\t{n}").unwrap();
        }
    }
    std::fs::write(format!("{dir}/loss-{id}.tsv"), text).unwrap();
    println!(
        "SUPPORT id={id} minimal={arity:?} unused={}",
        pool.filter(|&i| freq[i][0] == 0).count()
    );
}
fn main() {
    let dir = std::env::args().nth(1).unwrap();
    for id in [4, 5, 7, 8] {
        let file = |name: &str| std::fs::read_to_string(format!("{dir}/{name}-{id}.tsv")).unwrap();
        let pool = file("pool")
            .lines()
            .skip(1)
            .map(|l| l.split_once('\t').unwrap().0.parse::<usize>().unwrap())
            .collect::<Vec<_>>();
        let first = pool[0];
        let last = *pool.last().unwrap();
        assert!(pool.into_iter().eq(first..=last));
        let rows = file("cases")
            .lines()
            .skip(1)
            .map(|l| {
                let b = l.split('\t').collect::<Vec<_>>();
                let (kinds, edges) = reduce(b[6], first);
                let mut vertices = edges.iter().flatten().copied().collect::<Vec<_>>();
                vertices.sort_unstable();
                vertices.dedup();
                Orbit {
                    w: if b[2] == "0" { 1 } else { 2 },
                    len: b[4].parse().unwrap(),
                    kinds,
                    edges,
                    vertices,
                }
            })
            .collect::<Vec<_>>();
        profile(&dir, id, &rows, first..=last);
        cover::certify(&dir, id, &rows, last + 1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn repeated_and_dominated() {
        let (k, v) = reduce("-20,-20;1,21;-20,23;-24,23", 20);
        assert_eq!(k, 7);
        assert_eq!(v, [[20, 20], [21, 21], [23, 24]]);
    }
    #[test]
    fn deletion_overlap() {
        let (a, b) = blockers(&[[20, 21]]);
        assert_eq!(a, BTreeSet::from([20, 21]));
        assert!(b.is_empty());
        let (a, b) = blockers(&[[20, 21], [20, 22]]);
        assert_eq!(a, BTreeSet::from([20]));
        assert_eq!(b, BTreeSet::from([[21, 22]]));
    }
}

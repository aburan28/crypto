//! Reuse the previous verifier arithmetic and pair numbering, enumerate triples independently.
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

type Cost = (u8, u8);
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
fn reduce(all: &BTreeSet<Cost>) -> Vec<Cost> {
    all.iter()
        .copied()
        .filter(|&(p, t)| {
            !all.iter()
                .any(|&(x, y)| x <= p && y <= t && (x, y) != (p, t))
        })
        .collect()
}
// The active triangle shrinks strictly with every comparison.
fn scan(a: &[(V, usize, u8)], ties: &[V]) -> (BTreeSet<Cost>, usize) {
    use std::cmp::Ordering::*;
    let mut costs = BTreeSet::new();
    let mut comparisons = 0;
    for v in ties {
        let (mut left, mut end) = (0, a.len());
        while left < end {
            let (x, k, h) = a[left];
            let (y, l, g) = a[end - 1];
            comparisons += 1;
            let cmp = (0..10)
                .map(|i| (x[i] + y[i]).cmp(&v[i]))
                .find(|&d| d != Equal)
                .unwrap_or(Equal);
            match cmp {
                Less => left += 1,
                Greater => end -= 1,
                Equal => {
                    let cost = match (k, l) {
                        (2, 3) => (h, g),
                        (3, 2) => (g, h),
                        (3, 3) => (0, h.max(g)),
                        _ => panic!("shorter original word"),
                    };
                    costs.insert(cost);
                    left += 1;
                    end -= 1;
                }
            }
        }
    }
    (costs, comparisons)
}
type Key = [usize; 3];
fn key(r: &[&str]) -> Key {
    std::array::from_fn(|i| r[i].parse().unwrap())
}
type Poly = [Vec<i32>; 3];
struct Proof {
    model: Model,
    polys: HashMap<i32, Poly>,
}
impl Proof {
    fn new(dir: &str, id: usize, a: &Letters) -> Self {
        let prev = format!("{dir}/two");
        let pairs = a
            .iter()
            .filter(|(i, _)| i.abs() < TRIPLE)
            .map(|(k, v)| (*k, *v))
            .collect();
        let model = Model::new(&prev, id, &pairs);
        let limit = match id {
            5 => 6,
            7 => 8,
            _ => 10,
        };
        let mut points = HashMap::new();
        let data = std::fs::read(format!("{prev}/lookup-{id}.bin")).unwrap();
        assert_eq!(data.len() % 16, 0);
        for b in data.as_chunks::<16>().0 {
            if b[8] <= limit {
                continue;
            }
            let u = |i| usize::from(u16::from_le_bytes([b[i], b[i + 1]]));
            assert!(points
                .insert([u(0), u(2), u(4)], (b[6], b[7], u(10)))
                .is_none());
        }
        let mut polys = HashMap::new();
        for row in tsv(dir, "catalog", id).lines().skip(1) {
            let r = row.split('\t').collect::<Vec<_>>();
            let j = r[0].parse::<i32>().unwrap();
            let v = label(r[4]);
            let w = nums(r[3]);
            assert!(j > 0 && kind(j) >= 2);
            assert_eq!(kind(w[0]) + kind(w[1]), kind(j));
            assert_eq!(add(a[&w[0]].0, a[&w[1]].0), v);
            assert_eq!((v, height(v)), a[&j]);
            assert_eq!(r[1], r[2]);
            assert_eq!(r[1], height(v).to_string());
            assert!(polys
                .insert(j, std::array::from_fn(|i| nums(r[5 + i])))
                .is_none());
        }
        let rows = tsv(dir, "answers", id);
        let ties = tsv(dir, "ties", id);
        let mut it = ties.lines().skip(1);
        let mut compact = tsv(dir, "five", id)
            .lines()
            .skip(1)
            .map(String::from)
            .collect::<Vec<_>>()
            .into_iter();
        let mut lifts = tsv(dir, "lifts", id)
            .lines()
            .skip(1)
            .map(String::from)
            .collect::<Vec<_>>()
            .into_iter();
        let mut rem = [0usize; 2];
        for row in rows.lines().skip(1) {
            let r = row.split('\t').collect::<Vec<_>>();
            let line = it.next().unwrap();
            let k = key(&r);
            let (h, l, n) = points.remove(&k).unwrap();
            assert_eq!(r[3], h.to_string());
            assert_eq!(r[4], l.to_string());
            let f = line.split('\t').collect::<Vec<_>>();
            assert_eq!(key(&f), k);
            let v = f[3].split(';').map(label).collect::<BTreeSet<_>>();
            assert_eq!(v.len(), n);
            let fibre = model.fibre(k[0] as i64);
            for x in v {
                assert_eq!(height(x), h);
                assert_eq!(fibre.at(x), (k[1] as i64, k[2] as i64));
            }
            if l == 5 {
                assert_eq!(
                    compact.next().unwrap(),
                    format!("{}\t{}", r[..4].join("\t"), r[6..9].join("\t"))
                );
                assert_eq!(lifts.next().unwrap(), line)
            } else {
                assert_eq!(r[9], "-");
                rem[l as usize - 3] += if k[2] == 0 { 1 } else { 2 };
            }
        }
        assert!(
            points.is_empty()
                && it.next().is_none()
                && compact.next().is_none()
                && lifts.next().is_none()
        );
        println!(
            "RESIDUAL id={id} trial={limit} three={} four={} polynomials={}",
            rem[0],
            rem[1],
            polys.len()
        );
        Self { model, polys }
    }
    fn replay(&self, [s, x, y]: Key, i: i32, j: i32, a: &Letters) {
        let s = s as i64;
        let fibre = self.model.fibre(s);
        let f = &self.model.f;
        let eval = |k: i32| {
            let q = f.value(s, &self.polys[&k.abs()]);
            let q = if k < 0 { f.neg(q) } else { q };
            assert_eq!(fibre.at(a[&k].0), q);
            q
        };
        let u = eval(i);
        let v = eval(j);
        // Recover the curve coefficient independently from two atoms.
        let pts = [O, fibre.word(&[1]), fibre.word(&[2])];
        let c = if pts[1].0 != pts[2].0 {
            f.coefficient(&pts)
        } else {
            f.coefficient(&(0..=272).map(|k| fibre.word(&[k])).collect::<Vec<_>>())
        };
        let q = (x as i64, y as i64);
        assert_eq!(f.plus(c, u, v), q);
        assert_eq!(f.plus(c, f.neg(u), f.neg(v)), f.neg(q));
    }
}

fn parse(s: &str) -> Vec<[i32; 4]> {
    s.split(';')
        .filter(|&r| r != "-")
        .map(|r| nums(r).try_into().unwrap())
        .collect()
}
fn main() {
    let arg = std::env::args().nth(1).unwrap();
    let small = arg == "--compact";
    let dir = if small { "records" } else { &arg };
    let mut cases = vec![];
    let mut axes = [BTreeSet::from([0]), BTreeSet::from([0])];
    for id in [4, 5, 7, 8] {
        let mut a = alphabet(id);
        let entries = extend(&mut a);
        let mut sizes = BTreeMap::new();
        for &(v, l, h) in &entries {
            if v > [0; 10] && l >= 2 {
                *sizes.entry((l, h)).or_insert(0usize) += 1;
                axes[l - 2].insert(h);
            }
        }
        let mut hist = String::from("length\theight\tclasses\n");
        for ((l, h), n) in sizes {
            hist += &format!("{l}\t{h}\t{n}\n")
        }
        assert_eq!(hist, tsv(dir, "sizes", id));
        let limit = match id {
            5 => 6,
            7 => 8,
            _ => 10,
        };
        assert!(entries.iter().all(|&(_, l, h)| l != 3 || h > limit));
        let proof = (!small).then(|| Proof::new(dir, id, &a));
        let mut worst = 0;
        let mut comp = 0;
        let mut count = 0;
        let data = tsv(dir, "lifts", id);
        let mut lines = data.lines().skip(1);
        let mut seen = HashSet::new();
        for row in tsv(dir, "five", id).lines().skip(1) {
            let r = row.split('\t').collect::<Vec<_>>();
            let k = key(&r);
            assert!(seen.insert(k));
            let f = lines.next().unwrap().split('\t').collect::<Vec<_>>();
            assert_eq!(key(&f), k);
            let v = f[3].split(';').map(label).collect::<Vec<_>>();
            assert!(v.windows(2).all(|x| x[0] < x[1]));
            assert!(v.iter().all(|&x| height(x).to_string() == r[3]));
            let (costs, n) = scan(&entries, &v);
            comp += n;
            for i in 0..3 {
                let filter = costs
                    .iter()
                    .copied()
                    .filter(|&(p, _)| match i {
                        0 => p != 0,
                        1 => p == 0,
                        _ => true,
                    })
                    .collect();
                let expected = reduce(&filter);
                if small && i < 2 {
                    let prices = expected
                        .iter()
                        .map(|(p, t)| format!("{p},{t}"))
                        .collect::<Vec<_>>()
                        .join(";");
                    assert_eq!(r[4 + i], if prices.is_empty() { "-" } else { &prices });
                    continue;
                }
                let got = parse(r[4 + i]);
                assert_eq!(got.len(), expected.len());
                for ([b, t, x, y], c) in got.into_iter().zip(expected) {
                    assert_eq!((b, t), (i32::from(c.0), i32::from(c.1)));
                    let (u, h) = a[&x];
                    let (w, g) = a[&y];
                    assert!(v.contains(&add(u, w)));
                    assert_eq!(kind(y), 3);
                    if b == 0 {
                        assert_eq!(kind(x), 3);
                        assert_eq!(c.1, h.max(g))
                    } else {
                        assert_eq!(kind(x), 2);
                        assert_eq!(c, (h, g))
                    }
                    if i < 2 {
                        if let Some(ref proof) = proof {
                            proof.replay(k, x, y, &a)
                        }
                    }
                }
            }
            let mult = if k[2] == 0 { 1 } else { 2 };
            count += mult;
            worst = worst.max(costs.iter().map(|&(b, t)| b.max(t)).min().unwrap());
            cases.push((id, mult, costs));
        }
        assert!(lines.next().is_none());
        let bounds = tsv("../smoothness_k3_two_20261211/records", "counts", id);
        let rows = bounds
            .lines()
            .skip(1)
            .map(|r| {
                r.split('\t')
                    .map(|x| x.parse::<usize>().unwrap())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let finite = rows.iter().find(|r| r[3] + r[4] == 0).unwrap()[0];
        assert_eq!(count, rows[0][5]);
        assert!(finite > limit as usize && finite == limit as usize + 2);
        let all = finite.max(worst as usize);
        println!("CHECK id={id} five={count} comparisons={comp} five_cap={worst} all_cap={all}");
    }
    let mut grid = String::from("fixture\tP\tT\tneither\tmixed_only\tdouble_only\tboth\n");
    for id in [4, 5, 7, 8, 0] {
        for p in &axes[0] {
            for t in &axes[1] {
                let mut tally = [0; 4];
                for (s, n, cost) in &cases {
                    if id != 0 && s != &id {
                        continue;
                    }
                    let mut b = 0;
                    for (x, y) in cost {
                        if x <= p && y <= t {
                            b |= if *x == 0 { 2 } else { 1 }
                        }
                    }
                    tally[b] += n
                }
                let [w, x, y, z] = tally;
                grid += &format!("{id}\t{p}\t{t}\t{w}\t{x}\t{y}\t{z}\n");
            }
        }
    }
    assert_eq!(
        grid,
        std::fs::read_to_string(format!("{dir}/grid.tsv")).unwrap()
    );
    println!("GRID rows={}", grid.lines().count() - 1);
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn tradeoffs() {
        let all = BTreeSet::from([(6, 20), (8, 14), (12, 12), (0, 16), (10, 18)]);
        assert_eq!(reduce(&all), [(0, 16), (8, 14), (12, 12)]);
    }
    #[test]
    fn diagonal_and_opposites() {
        let v = |x| {
            let mut r = [0; 10];
            r[0] = x;
            r
        };
        let a = [(v(-3), 3, 10), (v(-1), 2, 6), (v(1), 2, 6), (v(3), 3, 10)];
        assert_eq!(
            scan(&a, &[v(6), v(-4)]).0,
            BTreeSet::from([(0, 10), (6, 10)])
        )
    }
}

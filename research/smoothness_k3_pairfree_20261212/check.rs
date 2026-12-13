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

const P: [u8; 8] = [0, 6, 8, 10, 12, 14, 16, 32];
type Caps = [u8; 8];
type Rates = BTreeMap<(u8, u8, Caps), usize>;
type Price = (V, u8);

struct Bounds {
    old: Vec<V>,
    long: HashMap<V, u8>,
    pairs: Vec<Price>,
    triples: Vec<Price>,
    needed: HashMap<V, (u8, Caps)>,
}
impl Bounds {
    fn new(entries: Vec<(V, usize, u8)>) -> Self {
        let mut old = vec![];
        let mut pairs = vec![];
        let mut triples = vec![];
        for (v, k, h) in entries {
            match k {
                0 | 1 => old.push(v),
                2 => pairs.push((v, h)),
                3 => triples.push((v, h)),
                _ => unreachable!(),
            }
        }
        let long = triples.iter().copied().collect();
        Self {
            old,
            pairs,
            triples,
            long,
            needed: HashMap::new(),
        }
    }
    fn require(&mut self, ties: &[V], one: u8, rates: Caps) {
        let mut single = 255;
        for &v in ties {
            let z = pos(v);
            let (h, demands) = self.needed.entry(z).or_insert_with(|| {
                let rate = self
                    .old
                    .iter()
                    .filter_map(|&x| self.long.get(&add(z, x)))
                    .min()
                    .copied()
                    .unwrap_or(255);
                (rate, [0; 8])
            });
            single = single.min(*h);
            for (b, k) in demands.iter_mut().zip(rates) {
                *b = (*b).max(k);
            }
        }
        assert_eq!(one, single);
        assert!(one >= rates[0]);
    }
    // At equality both ends have unique complements. Advancing only the
    // smaller end (or retreating the larger) cannot discard a solution.
    fn scan(v: V, lower: &Caps, a: &[Price], b: &[Price], double: bool) -> usize {
        use std::cmp::Ordering::*;
        let (mut i, mut j, mut steps) = (0, b.len(), 0);
        while i < a.len() && j > 0 && (!double || i < j) {
            let (x, h) = a[i];
            let (y, t) = b[j - 1];
            steps += 1;
            match (0..10)
                .map(|k| (x[k] + y[k]).cmp(&v[k]))
                .find(|&c| c != Equal)
                .unwrap_or(Equal)
            {
                Less => i += 1,
                Greater => j -= 1,
                Equal => {
                    if double {
                        assert!(h.max(t) >= lower[0]);
                    } else {
                        assert!(t >= lower[P.binary_search(&h).unwrap()]);
                    }
                    i += 1;
                    j -= 1;
                }
            }
        }
        steps
    }
    fn prove(&self) -> usize {
        let first = self.triples.iter().map(|r| r.1).min().unwrap();
        let mut shells = BTreeMap::new();
        let mut count = 0;
        for (&v, (_, lower)) in &self.needed {
            if lower[0] <= first {
                continue;
            }
            let last = P
                .iter()
                .zip(lower)
                .filter(|(_, h)| **h > first)
                .map(|(&p, _)| p)
                .max()
                .unwrap();
            let (pair, triple) = shells.entry((last, lower[0])).or_insert_with(|| {
                let small = self
                    .pairs
                    .iter()
                    .copied()
                    .filter(|&(_, h)| h <= last)
                    .collect::<Vec<_>>();
                let big = self
                    .triples
                    .iter()
                    .copied()
                    .filter(|&(_, h)| h < lower[0])
                    .collect::<Vec<_>>();
                (small, big)
            });
            count += Self::scan(v, lower, triple, triple, true);
            count += Self::scan(v, lower, pair, triple, false);
        }
        count
    }
}
fn check_word(a: &Letters, ties: &[V], w: [i32; 2]) -> (u8, u8) {
    let (mut p, mut t) = (0, 0);
    let mut v = [0; 10];
    for j in w {
        let (x, h) = a[&j];
        v = add(v, x);
        match kind(j) {
            3 => t = t.max(h),
            2 => p = p.max(h),
            _ => assert_eq!(h, 0),
        }
    }
    assert!(ties.contains(&v));
    (p, t)
}
fn prices(costs: &[(u8, u8)], pair: u8) -> Caps {
    assert!(!costs.is_empty());
    assert!(costs.windows(2).all(|w| w[0].0 < w[1].0 && w[0].1 > w[1].1));
    assert_eq!(costs.iter().find(|r| r.1 == 0).map_or(255, |r| r.0), pair);
    P.map(|p| {
        costs
            .iter()
            .filter(|r| r.0 <= p)
            .map(|r| r.1)
            .min()
            .unwrap_or(255)
    })
}
fn compact(id: usize, a: &Letters, bounds: &mut Bounds) {
    let mut rows = 0;
    for line in tsv("records", "examples", id).lines().skip(1) {
        let r = line.split('\t').collect::<Vec<_>>();
        let ties = r[9].split(';').map(label).collect::<Vec<_>>();
        assert!(ties.iter().all(|&v| height(v).to_string() == r[4]));
        let costs = r[8]
            .split(';')
            .map(|s| {
                let [p, t, x, y]: [i32; 4] = nums(s).try_into().unwrap();
                let c = check_word(a, &ties, [x, y]);
                assert_eq!((p, t), (i32::from(c.0), i32::from(c.1)));
                c
            })
            .collect::<Vec<_>>();
        bounds.require(
            &ties,
            r[7].parse().unwrap(),
            prices(&costs, r[6].parse().unwrap()),
        );
        rows += 1;
    }
    println!("SAMPLE id={id} cases={rows} comparisons={}", bounds.prove());
}
mod full;
fn main() {
    let dir = std::env::args().nth(1).unwrap();
    for id in [4, 5, 7, 8] {
        let mut a = alphabet(id);
        let mut bounds = Bounds::new(extend(&mut a));
        if dir == "--compact" {
            compact(id, &a, &mut bounds);
        } else {
            full::verify(&dir, id, &a, &mut bounds);
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    #[should_panic]
    fn detects_diagonal() {
        let v = [1; 10];
        Bounds::scan(add(v, v), &[14; 8], &[(v, 12)], &[(v, 12)], true);
    }
    #[test]
    #[should_panic]
    fn detects_cheaper_mixed() {
        let v = [1; 10];
        Bounds::scan(
            v,
            &[16, 14, 0, 0, 0, 0, 0, 0],
            &[([0; 10], 6)],
            &[(v, 12)],
            false,
        );
    }
    #[test]
    fn incomparable() {
        assert_eq!(
            prices(&[(0, 16), (12, 14)], 255),
            [16, 16, 16, 16, 14, 14, 14, 14]
        );
    }
}

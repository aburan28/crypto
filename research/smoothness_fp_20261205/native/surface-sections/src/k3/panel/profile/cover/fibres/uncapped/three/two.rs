//! Cost of a minimum-height lift in at most two capped letters.
//! The old census remains authoritative for points of old length <= 2.
use super::*;
use std::io::{BufWriter, Write as IoWrite};
mod census;
pub(in crate::k3::panel) mod free;

const NEVER: u8 = 255;
#[derive(Clone, Copy)]
struct Pair {
    cap: u8,
    word: [i32; 2],
}
const NONE: Pair = Pair {
    cap: NEVER,
    word: [0; 2],
};
fn flip(j: i32) -> i32 {
    if (1..=272).contains(&j) {
        273 - j
    } else {
        -j
    }
}
fn orient(v: Label, i: i32) -> Label {
    v.map(|x| x * i.signum())
}
fn position(i: i32) -> usize {
    i.unsigned_abs() as usize - 1
}

// Each key is for the positive representative. The first pair to reach
// it minimizes the larger of the two charges, since letters are sorted.
fn prices(entries: &[Entry], a: &[Letter]) -> Vec<Pair> {
    let index = entries
        .iter()
        .enumerate()
        .map(|(i, e)| (split::pack(&e.v), i))
        .collect::<HashMap<_, _>>();
    assert_eq!(index.len(), entries.len());
    let keys = a.iter().map(|x| split::pack(&x.v)).collect::<Vec<_>>();
    let mut result = vec![NONE; entries.len()];
    assert!(a.windows(2).all(|w| w[0].cap <= w[1].cap));
    for (i, x) in a.iter().enumerate() {
        for (j, y) in a[..=i].iter().enumerate() {
            let z = keys[i] + keys[j];
            if z <= 0 {
                continue;
            }
            if let Some(&k) = index.get(&z) {
                if result[k].cap == NEVER {
                    assert_eq!(plus(&x.v, &y.v), entries[k].v);
                    result[k] = Pair {
                        cap: x.cap as u8,
                        word: [x.id, y.id],
                    };
                }
            }
        }
    }
    result
}

#[derive(Clone)]
struct Target {
    q: Pt,
    h: u8,
    len: u8,
    v: Label,
    n: Option<usize>,
}
fn patches(id: usize, old: &str) -> BTreeMap<(u64, u64), Target> {
    let data = std::fs::read_to_string(format!("{old}/new-{id}.tsv")).unwrap();
    let mut result = BTreeMap::new();
    for line in data.lines().skip(1) {
        let r = line.split('\t').collect::<Vec<_>>();
        let q = Pt {
            x: r[1].parse().unwrap(),
            y: r[2].parse().unwrap(),
            inf: false,
        };
        let t = Target {
            q,
            h: r[3].parse().unwrap(),
            len: r[5].parse().unwrap(),
            v: recover::label(r[6]),
            n: Some(r[4].parse().unwrap()),
        };
        assert!(t.h > 18);
        assert!(result.insert((r[0].parse().unwrap(), q.x), t).is_none());
    }
    result
}
struct Sweep<'a> {
    entries: &'a [Entry],
    plan: evaluate::Plan,
    prices: Vec<Pair>,
}
impl Sweep<'_> {
    fn fibre(&self, c: Curve, pts: [Pt; 10], targets: &[Target]) -> (Vec<Vec<i32>>, usize) {
        let mut hits = vec![vec![]; targets.len()];
        let Some(max) = targets.iter().map(|a| a.h).max() else {
            return (hits, 0);
        };
        let mut index = vec![usize::MAX; c.f.p as usize];
        for (k, t) in targets.iter().enumerate() {
            index[t.q.x as usize] = k
        }
        let end = self.entries.partition_point(|x| x.h <= max);
        let pairs = &self.plan.pairs[..end];
        let cut = pairs
            .iter()
            .map(|(i, j)| i.max(j))
            .max()
            .copied()
            .unwrap()
            .max(20)
            - 20;
        let mut points = Vec::with_capacity(21 + cut);
        points.push(INF);
        points.extend(pts);
        points.extend(pts.map(|q| c.neg(q)));
        for &(i, j) in &self.plan.sums[..cut] {
            points.push(self.plan.add(c, points[i], points[j]))
        }
        for (k, &(i, j)) in pairs.iter().enumerate() {
            let q = self.plan.add(c, points[i], points[j]);
            if q.inf {
                continue;
            }
            let m = index[q.x as usize];
            if m == usize::MAX {
                continue;
            }
            let t = &targets[m];
            assert!(self.entries[k].h >= t.h);
            if self.entries[k].h != t.h {
                continue;
            }
            let j = k as i32 + 1;
            if q == t.q {
                hits[m].push(j)
            }
            if c.neg(q) == t.q {
                hits[m].push(-j)
            }
        }
        (hits, cut + end)
    }
}
pub(in crate::k3::panel) fn run(id: usize, m: &Model, rank: usize, d: i128, old: &str, out: &str) {
    let g = Geometry::new(m);
    let extra = Extra::new(m, &g, id);
    let e = extra.as_ref();
    let lat = Lattice::certify(rank, d, e);
    assert!(lat.outside.is_none());
    let rows = std::fs::read_to_string(format!("{old}/fibres-{id}.tsv")).unwrap();
    let top = rows
        .lines()
        .skip(1)
        .filter_map(|line| line.split('\t').nth(4)?.parse::<i32>().ok())
        .max()
        .unwrap();
    let mut entries = lat
        .through(top)
        .into_iter()
        .filter(|v| *v > [0; 10])
        .map(|v| Entry {
            h: lat.height(&v) as u8,
            v,
            extra: 0,
            word: vec![],
        })
        .collect::<Vec<_>>();
    entries.sort_unstable_by_key(|e| (e.h, e.v));
    let letters = alphabet(&lat, id);
    let (samples, catalog) = emit::catalog(id, &g, e, &lat, &letters, out);
    let sweep = Sweep {
        entries: &entries,
        plan: evaluate::Plan::new(&g, e, &[], &entries),
        prices: prices(&entries, &letters),
    };
    println!(
        "SETUP id={id} top={top} positive={} padded={} trials={} slots={} samples={samples}",
        entries.len(),
        letters.len(),
        letters.len() * (letters.len() + 1) / 2,
        catalog.len()
    );
    let mut census = census::Stats::new(id, out);
    let mut upper = patches(id, old);
    let names = std::fs::read_to_string(format!("{old}/base/labels-{id}.tsv"))
        .unwrap()
        .lines()
        .skip(1)
        .map(|line| recover::label(line.split('\t').nth(2).unwrap()))
        .collect::<Vec<_>>();
    let mut file = std::io::BufReader::new(
        std::fs::File::open(format!("{old}/base/points-{id}.bin")).unwrap(),
    );
    for (s, line) in rows.lines().skip(1).enumerate() {
        let s = s as u64;
        let r = line.split('\t').collect::<Vec<_>>();
        let c = evaluate::curve(&g, s);
        assert_eq!(s.to_string(), r[0]);
        assert_eq!(c.is_singular(), r[1] == "singular");
        if c.is_singular() {
            continue;
        }
        let mut buf = vec![0u8; 16 * r[2].parse::<usize>().unwrap()];
        file.read_exact(&mut buf).unwrap();
        let mut targets = vec![];
        let mut hist = [0usize; 6];
        for a in buf.as_chunks::<16>().0 {
            if a[6] == 255 {
                census.outside += 1;
                continue;
            }
            if a[7] <= 2 {
                hist[a[7] as usize] += 1;
                continue;
            }
            let q = parse(a);
            if q.y > c.f.p / 2 {
                continue;
            }
            let t = if a[6] == 254 {
                upper.remove(&(s, q.x)).unwrap()
            } else {
                let k = i32::from_le_bytes(a[8..12].try_into().unwrap());
                Target {
                    q,
                    h: a[6],
                    len: a[7],
                    v: orient(names[position(k)], k),
                    n: None,
                }
            };
            assert_eq!(q, t.q);
            hist[t.len as usize] += weight(q);
            if t.len >= 3 {
                targets.push(t)
            }
        }
        assert_eq!(hist.as_slice(), parse_list(r[7]));
        assert_eq!(hist.iter().sum::<usize>().to_string(), r[3]);
        census.old.iter_mut().zip(hist).for_each(|(x, n)| *x += n);
        assert!(targets.windows(2).all(|w| w[0].q.x < w[1].q.x));
        let (pts, _) = evaluate::basis(&g, e, c, s);
        let (hits, adds) = sweep.fibre(c, pts, &targets);
        census.adds += adds;
        let mut values = vec![None; letters.last().unwrap().id.unsigned_abs() as usize + 1];
        for (t, h) in targets.iter().zip(&hits) {
            let ans = census.record(&sweep, s, c.f.p, t, h);
            if ans.cap == NEVER {
                continue;
            }
            let [u, v] = ans.word.map(|j| {
                let key = j.abs();
                let value = *values[key as usize].get_or_insert_with(|| {
                    census.evals += 1;
                    evaluate::point(c.f, &catalog[&key].1, s)
                });
                if j < 0 {
                    c.neg(value)
                } else {
                    value
                }
            });
            assert_eq!(c.add(u, v), t.q);
            if weight(t.q) == 2 {
                assert_eq!(c.add(c.neg(u), c.neg(v)), c.neg(t.q))
            }
        }
    }
    assert!(upper.is_empty());
    assert_eq!(file.read(&mut [0u8]).unwrap(), 0);
    census.finish(id, out, &letters);
}

//! Independent calculation from signed atoms, integer arrays, and old words.
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::Read;
mod geometry;
use geometry::*;
type V = [i32; 10];
type Rates = HashMap<V, u8>;
type Letters = BTreeMap<i32, (V, u8)>;
const NEVER: u8 = 255;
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
// For each pair of sign classes only x+y and x-y matter. Compute minimum
// charges in reverse lexicographic order, independently of the native order.
fn rate(a: &Letters, rates: &mut Rates) -> usize {
    let mut u = a
        .values()
        .filter(|(v, _)| *v >= [0; 10])
        .copied()
        .collect::<Vec<_>>();
    u.sort_unstable_by(|x, y| y.cmp(x));
    let mut trials = 0;
    for (i, &(x, h)) in u.iter().enumerate() {
        for &(y, k) in &u[..=i] {
            for z in [add(x, y), add(y, inv(x))] {
                trials += 1;
                if let Some(c) = rates.get_mut(&z) {
                    *c = (*c).min(h.max(k))
                }
            }
        }
    }
    trials
}
fn slot(a: &Letters, w: [i32; 2], b: u8) -> Option<V> {
    if b == NEVER {
        assert_eq!(w, [0, 0]);
        return None;
    }
    let [(x, h), (y, k)] = w.map(|i| a[&i]);
    assert_eq!(h.max(k), b);
    Some(add(x, y))
}
fn sample(id: usize, a: &Letters) {
    let rows = tsv("records", "examples", id);
    let mut costs = Rates::new();
    let mut worst = 0;
    let mut impossible = 0;
    for line in rows.lines().skip(1) {
        let r = line.split('\t').collect::<Vec<_>>();
        for v in r[10].split(';').map(label) {
            costs.insert(pos(v), NEVER);
        }
    }
    let trials = rate(a, &mut costs);
    for line in rows.lines().skip(1) {
        let r = line.split('\t').collect::<Vec<_>>();
        let v = r[10].split(';').map(label).collect::<Vec<_>>();
        assert!(v.contains(&label(r[9])));
        assert!(v.iter().all(|&x| height(x).to_string() == r[4]));
        let b = v.iter().map(|&x| costs[&pos(x)]).min().unwrap();
        assert_eq!(b.to_string(), r[6]);
        assert_eq!(costs[&pos(label(r[9]))].to_string(), r[7]);
        assert_eq!(b == NEVER, r[5] == "5");
        if let Some(x) = slot(a, nums(r[8]).try_into().unwrap(), b) {
            assert!(v.contains(&x));
            worst = worst.max(b)
        } else {
            impossible += 1
        }
    }
    println!(
        "SAMPLE id={id} rows={} trials={trials} worst={worst} impossible_rows={impossible}",
        rows.lines().count() - 1
    );
}
fn main() {
    let dir = std::env::args().nth(1).unwrap();
    for id in [4, 5, 7, 8] {
        let a = alphabet(id);
        if dir == "--examples" {
            sample(id, &a)
        } else {
            verify(&dir, id, &a)
        }
    }
}

fn word16(a: &[u8], i: usize) -> usize {
    u16::from_le_bytes(a[i..i + 2].try_into().unwrap()) as usize
}
fn upper_label(a: &[u8]) -> V {
    std::array::from_fn(|i| i32::from(a[i] as i8))
}
fn raw(dir: &str, name: &str, id: usize) -> Vec<u8> {
    std::fs::read(format!("{dir}/{name}-{id}.bin")).unwrap()
}
struct Low {
    v: V,
    h: u8,
    word: Vec<usize>,
    cap: u8,
}
struct Higher {
    v: V,
    h: u8,
    n: usize,
    l: u8,
}
fn verify(dir: &str, id: usize, a: &Letters) {
    let model = Model::new(dir, id, a);
    let prev = format!("{dir}/uncapped");
    let base = format!("{prev}/base");
    let mut costs = Rates::new();
    let mut low = tsv(&base, "labels", id)
        .lines()
        .skip(1)
        .map(|line| {
            let r = line.split('\t').collect::<Vec<_>>();
            let v = label(r[2]);
            let word = nums(r[5]);
            assert_eq!(v, word.iter().fold([0; 10], |x, i| add(x, a[i].0)));
            let h = height(v);
            assert_eq!(r[1], h.to_string());
            costs.insert(pos(v), NEVER);
            Low {
                v,
                h,
                word: word
                    .iter()
                    .map(|&x| if x == -1000 { 1001 } else { x as usize })
                    .collect(),
                cap: NEVER,
            }
        })
        .collect::<Vec<_>>();
    assert!(low.windows(2).all(|w| w[0].h <= w[1].h));
    let mut patches = HashMap::new();
    for line in tsv(&prev, "new", id).lines().skip(1) {
        let r = line.split('\t').collect::<Vec<_>>();
        let t = Higher {
            v: label(r[6]),
            h: r[3].parse().unwrap(),
            n: r[4].parse().unwrap(),
            l: r[5].parse().unwrap(),
        };
        let key: [usize; 3] = std::array::from_fn(|i| r[i].parse().unwrap());
        assert!(patches.insert(key, t).is_none())
    }
    let upper = raw(dir, "upper", id);
    assert_eq!(upper.len() % 10, 0);
    for row in upper.as_chunks::<10>().0 {
        costs.insert(pos(upper_label(row)), NEVER);
    }
    let trials = rate(a, &mut costs);
    for e in &mut low {
        e.cap = costs[&pos(e.v)]
    }
    let mut high = upper.as_chunks::<10>().0.iter().map(|r| upper_label(r));
    let mut bin =
        std::io::BufReader::new(std::fs::File::open(format!("{base}/points-{id}.bin")).unwrap());
    let data = raw(dir, "lookup", id);
    assert_eq!(data.len() % 16, 0);
    let mut records = data.as_chunks::<16>().0.iter();
    let mut dist = BTreeMap::<(u8, u8, u8), usize>::new();
    let mut orbits = 0;
    let mut checked = 0;
    let mut improved = 0;
    let mut hits = vec![Vec::<(V, u8)>::new(); model.f.p as usize];
    for (s, line) in tsv(&prev, "fibres", id).lines().skip(1).enumerate() {
        let f = line.split('\t').collect::<Vec<_>>();
        if f[1] == "singular" {
            continue;
        }
        let mut buf = vec![0; 16 * f[2].parse::<usize>().unwrap()];
        bin.read_exact(&mut buf).unwrap();
        let fibre = model.fibre(s as i64);
        let mut rows = vec![];
        let mut top = 0;
        for b in buf.as_chunks::<16>().0 {
            let x = word16(b, 2);
            let y = word16(b, 4);
            if b[6] == 255 || b[7] < 3 || y as i64 > model.f.p / 2 {
                continue;
            }
            let t = if b[6] == 254 {
                patches.remove(&[s, x, y]).unwrap()
            } else {
                let i = i32::from_le_bytes(b[8..12].try_into().unwrap());
                let v = low[i.unsigned_abs() as usize - 1].v;
                Higher {
                    v: if i < 0 { inv(v) } else { v },
                    h: b[6],
                    l: b[7],
                    n: 0,
                }
            };
            if t.l < 3 {
                continue;
            }
            if t.h <= 18 {
                top = top.max(t.h)
            }
            rows.push((x, y, t));
        }
        let mut wanted = vec![0u8; hits.len()];
        for (x, _, t) in &rows {
            wanted[*x] = t.h;
            hits[*x].clear()
        }
        for e in low.iter().take_while(|e| e.h <= top).skip(1) {
            let (x, y) = fibre.word(&e.word);
            if x < 0 || wanted[x as usize] != e.h {
                continue;
            }
            let bucket = &mut hits[x as usize];
            if y <= model.f.p / 2 {
                bucket.push((e.v, e.cap))
            }
            if y == 0 || y > model.f.p / 2 {
                bucket.push((inv(e.v), e.cap))
            }
        }
        for (x, y, t) in rows {
            let q = (x as i64, y as i64);
            let ties = &mut hits[x];
            if t.h > 18 {
                for _ in 0..t.n {
                    let v = high.next().unwrap();
                    assert_eq!(height(v), t.h);
                    assert_eq!(fibre.at(v), q);
                    assert!(!ties.iter().any(|(u, _)| *u == v));
                    ties.push((v, costs[&pos(v)]))
                }
            }
            let b = records.next().unwrap();
            assert_eq!([word16(b, 0), word16(b, 2), word16(b, 4)], [s, x, y]);
            assert_eq!(word16(b, 10), ties.len());
            let cap = ties.iter().map(|r| r.1).min().unwrap();
            let original = ties.iter().find(|r| r.0 == t.v).unwrap().1;
            assert_eq!(b[6..10], [t.h, t.l, cap, original]);
            assert_eq!(cap == NEVER, t.l == 5);
            if let Some(v) = slot(a, [12, 14].map(|i| word16(b, i) as i16 as i32), cap) {
                assert!(ties.contains(&(v, cap)));
                assert_eq!(fibre.at(v), q);
            }
            let n = if y == 0 { 1 } else { 2 };
            *dist.entry((t.l, cap, original)).or_default() += n;
            if original != cap {
                improved += n
            }
            checked += ties.len();
            orbits += 1;
        }
    }
    assert!(records.next().is_none() && high.next().is_none() && patches.is_empty());
    assert_eq!(bin.read(&mut [0]).unwrap(), 0);
    let mut joint = String::from("old\tleast\tselected\tpoints\n");
    for ((l, c, o), n) in &dist {
        joint += &format!("{l}\t{c}\t{o}\t{n}\n")
    }
    assert_eq!(joint, tsv(dir, "joint", id));
    let mut counts = String::from("cap\tadded\tpadded\tthree_miss\tfour_miss\tfive_miss\n");
    let old = a.values().filter(|x| x.1 == 0).count();
    for b in a.values().map(|x| x.1).collect::<BTreeSet<_>>() {
        let n = a.values().filter(|x| x.1 <= b).count();
        let fail = |l| {
            dist.iter()
                .filter(|((k, c, _), _)| *k == l && *c > b)
                .map(|(_, n)| n)
                .sum::<usize>()
        };
        counts += &format!(
            "{b}\t{}\t{n}\t{}\t{}\t{}\n",
            (n - old) / 2,
            fail(3),
            fail(4),
            fail(5)
        );
    }
    assert_eq!(counts, tsv(dir, "counts", id));
    println!("CHECK id={id} trials={trials} orbits={orbits} ties={checked} improved={improved}");
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn repeated_and_opposite() {
        let unit = |i| {
            let mut v = [0; 10];
            v[0] = i;
            v
        };
        let a = Letters::from([(0, (unit(0), 0)), (1, (unit(2), 0)), (2, (unit(3), 8))]);
        let mut r = (0..=7).map(|i| (unit(i), NEVER)).collect();
        rate(&a, &mut r);
        assert_eq!(
            (0..=7).map(|i| r[&unit(i)]).collect::<Vec<_>>(),
            [0, 8, 0, 8, 0, 8, 8, NEVER]
        );
    }
    #[test]
    #[should_panic]
    fn rejects_understated_charge() {
        let a = alphabet(4);
        slot(&a, [5030, 2656], 10);
    }
    #[test]
    fn extra_is_free() {
        let a = alphabet(7);
        assert_eq!(height(a[&1000].0), 8);
        assert_eq!(a[&-1000].1, 0);
        assert_eq!(a.values().map(|x| x.1).max(), Some(32))
    }
}

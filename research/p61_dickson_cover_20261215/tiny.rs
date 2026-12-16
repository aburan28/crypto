// Fixed small prime cyclic groups. An axis denotes a pair of opposite letters.
use std::collections::{BTreeMap, BTreeSet};

type Net = [i8; 4];
type Support = BTreeSet<i32>;

fn norm(x: Net) -> i8 {
    x.iter().map(|v| v.abs()).sum()
}

fn pure(x: Net, d: i8) -> bool {
    x.iter().any(|v| v.abs() == d)
}

fn mono(x: Net, colors: usize) -> bool {
    (0..colors).any(|c| (0..4).all(|i| x[i] == 0 || i % colors == c))
}

// The whole parity ball, with one copy of each signed net.
fn ball(b: usize, d: i8) -> Vec<Net> {
    fn extend(x: Net, i: usize, left: i8, out: &mut Vec<Net>) {
        if i == 0 {
            if left % 2 == 0 {
                out.push(x);
            }
            return;
        }
        for a in -left..=left {
            let mut y = x;
            y[i - 1] = a;
            extend(y, i - 1, left - a.abs(), out);
        }
    }
    let mut out = Vec::new();
    extend([0; 4], b, d, &mut out);
    out
}

// Independent reference. Traverse actual legal ordered walks in the group.
fn walk(r: i32, labels: &[i32], n: usize, sum: i32, out: &mut Support) -> usize {
    if n == 7 {
        assert_ne!(sum, 0);
        out.insert(sum);
        return 1;
    }
    let mut total = 0;
    for &x in labels {
        if n != 0 && (sum == x || sum == r - x) {
            continue;
        }
        for a in [x, r - x] {
            total += walk(r, labels, n + 1, (sum + a) % r, out);
        }
    }
    total
}

#[derive(Default)]
struct Bucket {
    size: usize,
    pure_first: Net,
    mixed_first: Net,
}

struct Fixture {
    name: &'static str,
    r: i32,
    labels: &'static [i32],
}

impl Fixture {
    fn image(&self, x: Net) -> i32 {
        self.labels
            .iter()
            .zip(x)
            .map(|(a, b)| a * i32::from(b))
            .sum::<i32>()
            .rem_euclid(self.r)
    }

    // "Pure" means a full d-fold of one signed unit. A shorter net on
    // a single axis cannot be half of an excluded pure sevenfold.
    fn buckets(&self, list: &[Net], d: i8) -> BTreeMap<i32, Bucket> {
        let mut groups = BTreeMap::<i32, Bucket>::new();
        for &x in list {
            let g = groups.entry(self.image(x)).or_default();
            if g.size == 0 || pure(x, d) {
                g.pure_first = x;
            }
            if g.size == 0 || !pure(x, d) {
                g.mixed_first = x;
            }
            g.size += 1;
        }
        groups
    }

    fn verify(&self) {
        let b = self.labels.len();
        assert!((2..=4).contains(&b) && self.r > 14);
        assert!((2..self.r).all(|i| self.r % i != 0));
        assert!(self.labels.iter().all(|x| *x > 0 && 2 * x < self.r));
        assert_eq!(self.labels.iter().collect::<BTreeSet<_>>().len(), b);
        let mut legal = Support::new();
        let words = walk(self.r, self.labels, 0, 0, &mut legal);
        let required: BTreeSet<_> = ball(b, 7).into_iter().filter(|&x| !pure(x, 7)).collect();
        for (kind, d, colors) in [("A", 3, 3), ("B", 4, 2)] {
            let left: Vec<_> = ball(b, d)
                .into_iter()
                .filter(|&x| norm(x) == d && mono(x, colors))
                .collect();
            let right = ball(b, 7 - d);
            let l = self.buckets(&left, d);
            let r = self.buckets(&right, 7 - d);
            let mut formal = BTreeSet::new();
            let mut all = Support::new();
            let mut allow_pure = Support::new();
            let mut skip_ties = Support::new();
            let mut first_l = Support::new();
            let mut first_r = Support::new();
            let mut safe = Support::new();
            for &x in &left {
                let a = &l[&self.image(x)];
                for &y in &right {
                    let z = std::array::from_fn(|i| x[i] + y[i]);
                    let t = self.image(z);
                    if t != 0 {
                        allow_pure.insert(t);
                    }
                    if pure(z, 7) {
                        continue;
                    }
                    formal.insert(z);
                    if t == 0 {
                        continue;
                    }
                    all.insert(t);
                    let c = &r[&self.image(y)];
                    if a.size == 1 {
                        skip_ties.insert(t);
                    }
                    if a.pure_first == x {
                        first_l.insert(t);
                    }
                    if c.pure_first == y {
                        first_r.insert(t);
                    }
                    if a.mixed_first == x && c.mixed_first == y {
                        safe.insert(t);
                    }
                }
            }
            assert_eq!(formal, required);
            assert_eq!(all, legal);
            assert_eq!(safe, legal);
            if kind == "A" {
                assert_eq!(first_l, legal);
            }
            if self.name == "four_tie" && kind == "B" {
                // 4*16 = 3*1 + 61. Only the latter can accompany 3*16.
                assert_eq!(l[&64].size, 2);
                assert_eq!(l[&64].pure_first, [0, 4, 0, 0]);
                assert_eq!(l[&64].mixed_first, [3, 0, 1, 0]);
                assert_eq!(
                    legal.difference(&first_l).copied().collect::<Vec<_>>(),
                    [112, self.r - 112]
                );
            }
            if self.name == "residual_tie" && kind == "A" {
                // 4*16 = 1 - 2*257 + 577. Two units occupy each of
                // colors 0 and 2. The sole monochrome triple is 3*16.
                assert!(legal.contains(&112) && !first_r.contains(&112));
            }
            println!(
                "{},{},{b},{kind},{},{},{},{},{},{words},{},{},{},{},{},{}",
                self.name,
                self.r,
                left.len(),
                right.len(),
                l.len(),
                r.len(),
                formal.len(),
                all.len(),
                allow_pure.len() - all.len(),
                all.len() - skip_ties.len(),
                all.len() - first_l.len(),
                all.len() - first_r.len(),
                all.len() - safe.len()
            );
        }
    }
}

fn main() {
    println!("case,r,b,split,mono_nets,residual_nets,mono_images,residual_images,formal_covered,legal_words,support,allow_pure_extra,skip_mono_ties_lost,pure_first_mono_lost,pure_first_residual_lost,mixed_first_both_lost");
    for (name, r, labels) in [
        ("cancel", 53, &[2, 5][..]),
        ("visible", 127, &[1, 7, 18]),
        ("four", 2017, &[2, 5, 37, 257]),
        ("short5", 61, &[1, 4]),
        ("short6", 127, &[1, 7, 35]),
        ("dense", 53, &[1, 2, 3, 4]),
        ("four_tie", 1009, &[1, 16, 61]),
        ("residual_tie", 10009, &[1, 16, 257, 577]),
    ] {
        Fixture { name, r, labels }.verify();
    }
}

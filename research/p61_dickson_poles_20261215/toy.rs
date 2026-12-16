include!("poly.rs");
// Finite oracle data by circular convolution on the fixed controls.
// All endpoints at once. The decoder pays separately for each requested entry.
// Count support without any weights or tuple ordering. Enumerate signed
// vectors of odd norm at most seven, excluding pure norm-seven vectors.
fn census(a: &[usize], r: usize) -> Vec<(usize, usize)> {
    fn rec(a: &[usize], left: usize, t: usize, table: &mut [(usize, usize)]) {
        if let Some((&v, rest)) = a.split_first() {
            let r = table.len();
            rec(rest, left, t, table);
            for n in 1..=left.min(6) {
                for x in [v, r - v] {
                    rec(rest, left - n, (t + x * n) % r, table);
                }
            }
        } else if left % 2 == 0 {
            table[t].0 += 1;
            table[t].1 = table[t].1.min(7 - left);
        }
    }
    let mut table = vec![(0, 8); r];
    rec(a, 7, 0, &mut table);
    table
}
fn charge(k: usize, b: usize) -> u64 {
    if k == 1 {
        return 8;
    }
    let (mut g, mut jumps) = (1, 0);
    while g < k.min(b) {
        g = b.min(g + 1 + (g - 1) / 32);
        jumps += 1;
    }
    (1 + (4 + 5 + 6 + 7) * (2 * g - 1) + 6 * jumps) as u64
}

struct Toy {
    r: usize,
    tags: V,
    a: Vec<usize>,
    z: V,
    w: Vec<V>,
    sums: Vec<Vec<V>>,
    pair: Vec<Option<(usize, usize)>>,
}
#[derive(Default)]
struct Stats {
    lengths: [u64; 8],
    calls: [u64; 8],
    spectra: u64,
    nonempty: u64,
    mixed: u64,
    stages: u64,
    split: u64,
    steps: u64,
    retry: u64,
    pure: u64,
    high: u64,
}
impl Toy {
    fn new(r: usize, labels: &[usize]) -> Self {
        let a: Vec<_> = labels.iter().flat_map(|&x| [x, r - x]).collect();
        assert!((a.len() as F).pow(6) < P);
        let tags: V = (1..=labels.len() as F).collect();
        let z = samples(&tags, 14 * tags.len() + 1);
        let w: Vec<V> = z
            .iter()
            .map(|&u| tags.iter().map(|&d| inv(sub(1, u * d % P))).collect())
            .collect();
        let mut pair = vec![None; r];
        for (i, &x) in a.iter().enumerate() {
            for (j, &y) in a.iter().enumerate() {
                pair[(x + y) % r] = Some((i, j));
            }
        }
        let sums = w
            .iter()
            .map(|weights| {
                let mut first = vec![0; r];
                first[0] = 1;
                let mut out = vec![first];
                for m in 1..=7 {
                    let mut next = vec![0; r];
                    for (i, &x) in a.iter().enumerate() {
                        for (t, &c) in out[m - 1].iter().enumerate() {
                            let y = (t + x) % r;
                            next[y] += c * weights[i / 2];
                        }
                    }
                    next.iter_mut().for_each(|y| *y %= P);
                    out.push(next);
                }
                out
            })
            .collect();
        Self {
            r,
            tags,
            a,
            z,
            w,
            sums,
            pair,
        }
    }
    fn value(&self, m: usize, t: usize, pure: Option<usize>, j: usize) -> F {
        let mut y = self.sums[j][m][t];
        if let Some(i) = pure {
            if m * self.a[i] % self.r == t {
                y = sub(y, pow(self.w[j][i / 2], m));
            }
        }
        y
    }
    fn pure(&self, t: usize) -> Option<usize> {
        self.a.iter().position(|x| 7 * x % self.r == t)
    }
    fn check(&self, t: usize, ids: &[usize]) {
        assert_eq!(ids.len(), 7);
        assert!(ids.iter().any(|&i| i != ids[0]));
        assert_eq!(ids.iter().map(|&i| self.a[i]).sum::<usize>() % self.r, t);
    }
    fn triple(&self, t: usize) -> Option<Vec<usize>> {
        for (i, &x) in self.a.iter().enumerate() {
            if let Some((j, k)) = self.pair[(t + self.r - x) % self.r] {
                return Some(vec![i, j, k]);
            }
        }
        None
    }
    fn recover(
        &self,
        m: usize,
        t: usize,
        pure: Option<usize>,
        count: F,
        stats: &mut Stats,
    ) -> Vec<usize> {
        assert!(count > 0);
        if m == 3 {
            return self.triple(t).unwrap();
        }
        let mut g = 1;
        let mut s = vec![count];
        loop {
            let d = m * g;
            let n = 2 * d - m + 1;
            for j in s.len()..n {
                s.push(self.value(m, t, pure, j));
                stats.calls[m] += 1;
            }
            stats.stages += 1;
            if let Some(ax) = fit(&self.z[..n], &s, d, m).and_then(|q| extract(q, &self.tags)) {
                if ax.len() == m {
                    for mask in 0..1usize << m {
                        let ids: Vec<_> = ax
                            .iter()
                            .enumerate()
                            .map(|(i, &a)| 2 * a + ((mask >> i) & 1))
                            .collect();
                        if ids.iter().all(|&i| Some(i) == pure) {
                            continue;
                        }
                        if ids.iter().map(|&i| self.a[i]).sum::<usize>() % self.r == t {
                            stats.split += 1;
                            return ids;
                        }
                    }
                }
                if g > 1 {
                    for i in 2 * ax[0]..2 * ax[0] + 2 {
                        let next = (t + self.r - self.a[i]) % self.r;
                        let forbid = pure.filter(|&y| y == i);
                        if m == 4 {
                            let Some(mut v) = self.triple(next) else {
                                continue;
                            };
                            // A stored pair might itself give a forbidden pure completion.
                            if v.iter().all(|&y| Some(y) == forbid) {
                                let Some(z) = self.nonpure_triple(next, i) else {
                                    continue;
                                };
                                v = z;
                            }
                            v.push(i);
                            stats.steps += 1;
                            return v;
                        }
                        stats.calls[m - 1] += 1;
                        let c = self.value(m - 1, next, forbid, 0);
                        if c != 0 {
                            let mut v = self.recover(m - 1, next, forbid, c, stats);
                            v.push(i);
                            stats.steps += 1;
                            return v;
                        }
                    }
                }
            }
            assert!(g < self.tags.len());
            g = (g + 1 + (g - 1) / 32).min(self.tags.len());
            stats.retry += 1;
        }
    }
    fn nonpure_triple(&self, t: usize, i: usize) -> Option<Vec<usize>> {
        for (j, &x) in self.a.iter().enumerate() {
            if j == i {
                continue;
            }
            if let Some((l, k)) = self.pair[(t + self.r - x) % self.r] {
                return Some(vec![j, l, k]);
            }
        }
        None
    }
    fn run(&self, stats: &mut Stats) {
        let a: Vec<_> = self.a.iter().step_by(2).copied().collect();
        let info = census(&a, self.r);
        for t in 1..self.r {
            stats.calls[7] += 1;
            let pure = self.pure(t);
            let c = self.value(7, t, pure, 0);
            if pure.is_some() {
                stats.pure += 1;
            }
            let (k, n) = info[t];
            assert_eq!(c == 0, k == 0);
            if c == 0 {
                continue;
            }
            let start = stats.calls.iter().sum::<u64>();
            stats.nonempty += 1;
            let mut ids = if let Some(i) = self.a.iter().position(|&x| x == t) {
                vec![i]
            } else if let Some(v) = self.triple(t) {
                v
            } else {
                stats.calls[5] += 1;
                let e = self.value(5, t, None, 0);
                if e > 0 {
                    self.recover(5, t, None, e, stats)
                } else {
                    self.recover(7, t, pure, c, stats)
                }
            };
            assert!(!ids.iter().any(|&i| ids.contains(&(i ^ 1))));
            assert_eq!(ids.len(), n);
            assert!(stats.calls.iter().sum::<u64>() - start <= charge(k, self.tags.len()));
            stats.lengths[ids.len()] += 1;
            stats.high = stats.high.max(stats.calls.iter().sum::<u64>() - start);
            while ids.len() < 7 {
                ids.extend([0, 1]);
            }
            self.check(t, &ids);
        }
    }
    fn controls(&self, stats: &mut Stats) {
        fn combos(
            c: &Toy,
            t: &mut [V],
            ids: &mut Vec<usize>,
            m: usize,
            lo: usize,
            stats: &mut Stats,
        ) {
            if ids.len() < m {
                for i in lo..c.a.len() {
                    ids.push(i);
                    combos(c, t, ids, m, i, stats);
                    ids.pop();
                }
                return;
            }
            let mut ways = (1..=m as F).product::<F>();
            let mut seen = [0; 8];
            let mut u = 0;
            for &i in ids.iter() {
                seen[i] += 1;
                ways /= seen[i];
                u += c.a[i];
            }
            u %= c.r;
            if m == 7 && ids[0] != ids[6] && u != 0 {
                stats.mixed += ways;
            }
            for (row, w) in t.iter_mut().zip(&c.w) {
                let value = ids.iter().fold(ways, |v, &i| v * w[i / 2] % P);
                row[u] = (row[u] + value) % P;
            }
        }
        for m in 1..=7 {
            let mut table = vec![vec![0; self.r]; self.w.len()];
            combos(self, &mut table, &mut vec![], m, 0, stats);
            for (j, row) in table.into_iter().enumerate() {
                assert_eq!(row, self.sums[j][m]);
                stats.spectra += self.r as u64;
            }
        }
    }
}
fn main() {
    assert!((2..=1001).all(|i| P % i != 0));
    cancellation();
    println!("case,order,screens,hits,one,three,five,seven,pure_images,extra4,extra5,extra6,extra7,max_extra,guesses,direct,poles,retry,mixed_words,scalar_cells");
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
        let c = Toy::new(r, labels);
        let mut s = Stats::default();
        c.controls(&mut s);
        c.run(&mut s);
        assert_eq!(s.lengths.iter().sum::<u64>(), s.nonempty);
        assert_eq!(s.stages, s.retry + s.split + s.steps);
        println!(
            "{name},{r},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}",
            r - 1,
            s.nonempty,
            s.lengths[1],
            s.lengths[3],
            s.lengths[5],
            s.lengths[7],
            s.pure,
            s.calls[4],
            s.calls[5],
            s.calls[6],
            s.calls[7] - (r - 1) as u64,
            s.high,
            s.stages,
            s.split,
            s.steps,
            s.retry,
            s.mixed,
            s.spectra
        );
    }
}

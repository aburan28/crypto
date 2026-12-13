use super::*;
use std::fmt::Write;
pub(super) struct Stats {
    modes: BTreeMap<(usize, usize), usize>,
    counts: [usize; 2],
    weights: Vec<Vec<usize>>,
    load: Vec<u64>,
    small: Vec<Vec<usize>>,
    allocated: HashSet<usize>,
    cut: BTreeSet<usize>,
    target: usize,
    keep: BTreeMap<usize, usize>,
    incidence: Vec<usize>,
    supports: String,
    chosen: String,
    n: usize,
}
impl Stats {
    pub fn new(id: usize, pool: &BTreeSet<usize>) -> Self {
        let size = pool.last().unwrap() + 1;
        let deletion = rec(id, "break");
        let target = deletion.first().map_or(0, |v| v[0]);
        let cut = deletion
            .iter()
            .map(|r| {
                assert_eq!(r[0], target);
                assert!(pool.contains(&r[1]));
                r[1]
            })
            .collect::<BTreeSet<_>>();
        assert_eq!(cut.len(), deletion.len());
        let kept = rec(id, "keep");
        let keep = kept
            .iter()
            .map(|v| {
                assert!(pool.contains(&v[0]));
                (v[0], v[1])
            })
            .collect::<BTreeMap<_, _>>();
        assert_eq!(keep.len(), kept.len());
        Self {
            modes: BTreeMap::new(),
            counts: [0; 2],
            weights: rec(id, "weights"),
            load: vec![0; size],
            small: rec(id, "lower"),
            allocated: HashSet::new(),
            cut,
            target,
            keep,
            incidence: vec![0; size],
            supports: "row\tkinds\tminimal\n".into(),
            chosen: "row\tx\ty\n".into(),
            n: 0,
        }
    }
    pub fn add(&mut self, i: usize, r: &[&str], found: &BTreeSet<W>, pool: &BTreeSet<usize>) {
        self.n += 1;
        let w = if r[2] == "0" { 1 } else { 2 };
        let mut raw = BTreeSet::new();
        let mut mask = 0;
        for &word in found {
            let mut s = word
                .map(|j| j.unsigned_abs() as usize)
                .into_iter()
                .filter(|j| pool.contains(j))
                .collect::<Vec<_>>();
            s.sort_unstable();
            mask |= match s.as_slice() {
                [_] => 1,
                [x, y] if x == y => 2,
                [_, _] => 4,
                _ => panic!("word without a top letter"),
            };
            s.dedup();
            raw.insert(s);
        }
        *self.modes.entry((r[4].parse().unwrap(), mask)).or_default() += w;
        let minimal = raw
            .iter()
            .filter(|e| e.len() == 1 || e.iter().all(|&j| !raw.contains(&[j][..])))
            .collect::<Vec<_>>();
        let mut used = HashSet::new();
        let mut cover = vec![];
        let mut matched = 0;
        let mut credits = BTreeMap::new();
        write!(self.supports, "{i}\t{mask}\t").unwrap();
        for (k, e) in minimal.iter().enumerate() {
            if k > 0 {
                self.supports.push(';');
            }
            let x = e[0];
            let y = *e.last().unwrap();
            write!(self.supports, "{x}").unwrap();
            if x != y {
                write!(self.supports, ",{y}").unwrap();
            }
            self.counts[e.len() - 1] += 1;
            if e.iter().all(|j| !used.contains(j)) {
                used.extend(e.iter().copied());
                matched += 1;
            }
            if i == self.target {
                assert!(e.iter().any(|j| self.cut.contains(j)));
            }
            if e.iter().all(|j| self.keep.contains_key(j)) {
                cover.push([x, y]);
            }
            for &j in e.iter() {
                credits.insert(j, 3 - e.len());
            }
        }
        self.supports.push('\n');
        assert!(matched >= self.cut.len() && self.cut.len() > 2);
        let [x, y] = cover[0];
        writeln!(self.chosen, "{i}\t{x}\t{y}").unwrap();
        for (&slot, &row) in &self.keep {
            if row == i {
                assert!(cover.iter().all(|e| e.contains(&slot)));
            }
        }
        assert_eq!(self.weights[i - 1][0], i);
        let weight = self.weights[i - 1][1] as u64;
        for (&j, &c) in &credits {
            self.incidence[j] += w;
            self.load[j] += weight * c as u64;
        }
        for a in &self.small {
            if a[0] == i {
                assert_eq!(a[1], minimal.iter().map(|e| e.len()).min().unwrap());
                for &j in credits.keys() {
                    assert!(self.allocated.insert(j));
                }
            }
        }
    }
    pub fn finish(self, id: usize, pool: &BTreeSet<usize>, dir: Option<&str>) {
        let n = pool.len();
        let expected = vec![vec![1, 0, n], vec![2, 0, n * (n - 1) / 2]];
        assert_eq!(expected, rec(id, "loss"));
        let modes = self
            .modes
            .into_iter()
            .map(|((l, k), w)| vec![l, k, w])
            .collect::<Vec<_>>();
        assert_eq!(modes, rec(id, "modes"));
        assert_eq!(self.weights.len(), self.n);
        assert_eq!(self.n == 0, self.cut.is_empty());
        assert!(self.target <= self.n);
        assert!(self
            .keep
            .values()
            .chain(self.small.iter().map(|r| &r[0]))
            .all(|r| (1..=self.n).contains(r)));
        let total = self.weights.iter().map(|v| v[1] as u64 * 2).sum::<u64>();
        let max = *self.load.iter().max().unwrap();
        let lb = total.div_ceil(max.max(1));
        let pack = self.small.iter().map(|r| r[1]).sum::<usize>();
        let mut single = String::from("slot\tincidence\tlost\n");
        for &j in pool {
            writeln!(single, "{j}\t{}\t0", self.incidence[j]).unwrap();
        }
        if let Some(d) = dir {
            assert_eq!(self.chosen, tsv(d, "chosen", id));
            assert_eq!(self.supports, tsv(d, "support", id));
            assert_eq!(single, tsv(d, "single", id));
            assert_eq!(tsv(d, "changes", id), "a\tb\toverlap\tnew\tlost\n");
        }
        let unused = pool.iter().filter(|&&j| self.incidence[j] == 0).count();
        println!("CERT id={id} minimal={:?} unused={unused} cut={} pack={pack} demand={total} max={max} lower={lb} upper={}",self.counts,self.cut.len(),self.keep.len());
    }
}

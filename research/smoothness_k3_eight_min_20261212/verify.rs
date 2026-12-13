//! Integer-only proof reader. No numerical solver, projection heuristic,
//! pivot choice, symmetry, or assumption that a singleton always works.
use std::collections::{BTreeMap, BTreeSet};
use std::io::BufRead;
const N: usize = 390;
type Slot = usize;
type Columns = BTreeMap<Slot, Vec<usize>>;
fn read(d: &str, file: &str) -> String {
    std::fs::read_to_string(format!("{d}/{file}")).unwrap()
}
fn num(s: &str) -> usize {
    s.parse().unwrap()
}
fn load(d: &str) -> Columns {
    let pool = read(d, "top/pool-8.tsv")
        .lines()
        .skip(1)
        .map(|line| num(line.split_once('\t').unwrap().0))
        .collect::<BTreeSet<_>>();
    assert_eq!(pool.len(), 16288);
    let mut cols = Columns::new();
    for line in read(d, "columns.tsv").lines() {
        let (j, r) = line.split_once('\t').unwrap();
        let indices = r.split(',').map(num).collect::<Vec<_>>();
        assert!(indices.iter().all(|&i| i < N) && indices.windows(2).all(|w| w[0] < w[1]));
        assert!(pool.contains(&num(j)) && cols.insert(num(j), indices).is_none());
    }
    let mut map = BTreeMap::new();
    for line in read(d, "map.tsv").lines() {
        let (j, k) = line.split_once('\t').unwrap();
        assert!(pool.contains(&num(j)) && cols.contains_key(&num(k)));
        assert!(map.insert(num(j), num(k)).is_none());
    }
    assert_eq!(map.len(), pool.len());
    let mut tally = [0usize; 2];
    let mut count = 0;
    for (i, line) in read(d, "top/support-8.tsv").lines().skip(1).enumerate() {
        let mut row = line.split('\t');
        assert_eq!(num(row.next().unwrap()), i + 1);
        let words = row.nth(1).unwrap();
        for w in words.split(';') {
            let edge = w.split(',').map(num).collect::<Vec<_>>();
            assert!((1..=2).contains(&edge.len()));
            tally[edge.len() - 1] += 1;
            assert!(edge.iter().all(|v| pool.contains(v)));
            assert!(edge.iter().any(|j| cols[&map[j]].binary_search(&i).is_ok()));
        }
        count += 1;
    }
    assert_eq!(count, N);
    assert_eq!(tally, [113002, 92734]);
    println!(
        "IMPLICATIONS rows={count} slots={} columns={} single={} joint={}",
        pool.len(),
        cols.len(),
        tally[0],
        tally[1]
    );
    cols
}

#[derive(Default)]
struct Counts {
    branches: usize,
    leaves: usize,
    depth: usize,
    entries: usize,
    loads: u64,
    min_gap: Option<u64>,
}
impl Counts {
    fn emit(&self, part: usize) {
        println!(
            "TREE {part} {} {} {} {} {} {}",
            self.branches,
            self.leaves,
            self.depth,
            self.entries,
            self.loads,
            self.min_gap.unwrap()
        );
    }
}
struct Tree<'a> {
    cols: &'a Columns,
    path: BTreeMap<Slot, bool>,
    used: BTreeSet<usize>,
    parts: Vec<(usize, BTreeMap<Slot, bool>)>,
    k: usize,
}
impl Tree<'_> {
    fn leaf(&self, mut w: [u64; N], m: &mut Counts) {
        let mut k = self.k;
        for (slot, &selected) in &self.path {
            if selected {
                k = k.checked_sub(1).unwrap();
                for &i in &self.cols[slot] {
                    w[i] = 0;
                }
            }
        }
        let sum = w.iter().sum::<u64>();
        let mut cap = 0;
        for (&slot, r) in self.cols {
            if !self.path.contains_key(&slot) {
                let load = r.iter().map(|&i| w[i]).sum::<u64>();
                cap = cap.max(load);
                m.loads += 1;
            }
        }
        let required = k as u64 * cap;
        assert!(
            sum > required,
            "unproved leaf demand {sum}, available {required}"
        );
        m.min_gap = Some(m.min_gap.unwrap_or(u64::MAX).min(sum - required));
        m.leaves += 1;
    }
    fn node(&mut self, lines: &mut impl Iterator<Item = String>, main: bool, m: &mut Counts) {
        m.depth = m.depth.max(self.path.len());
        let line = lines.next().expect("truncated proof");
        let mut it = line.split_whitespace();
        match it.next().unwrap() {
            "B" => {
                let j = num(it.next().unwrap());
                assert!(it.next().is_none() && self.cols.contains_key(&j));
                assert!(self.path.insert(j, true).is_none());
                m.branches += 1;
                self.node(lines, main, m);
                self.path.insert(j, false);
                self.node(lines, main, m);
                self.path.remove(&j);
            }
            "L" => {
                let mut w = [0u64; N];
                while let Some(s) = it.next() {
                    let i = num(s);
                    assert_eq!(w[i], 0);
                    let z = it.next().unwrap().parse::<u32>().unwrap();
                    assert!(z > 0);
                    w[i] = u64::from(z);
                    m.entries += 1;
                }
                self.leaf(w, m);
            }
            "P" if main => {
                let n = num(it.next().unwrap());
                assert!(n > 0 && it.next().is_none() && self.used.insert(n));
                self.parts.push((n, self.path.clone()));
            }
            _ => panic!("unknown proof record"),
        }
    }
    fn file(&mut self, d: &str, p: usize) -> Counts {
        let f = std::fs::File::open(format!("{d}/part-{p}")).unwrap();
        let mut it = std::io::BufReader::new(f).lines().map(Result::unwrap);
        let mut stats = Counts::default();
        self.node(&mut it, p == 0, &mut stats);
        assert!(it.next().is_none());
        stats
    }
}
fn main() {
    let args = std::env::args().collect::<Vec<_>>();
    let d = &args[1];
    let cols = load(d);
    let mut tree = Tree {
        cols: &cols,
        path: BTreeMap::new(),
        used: BTreeSet::new(),
        parts: vec![],
        k: 12,
    };
    let stats = tree.file(d, 0);
    stats.emit(0);
    let mut nodes = stats.branches;
    let mut leaves = stats.leaves;
    let parts = std::mem::take(&mut tree.parts);
    for (p, path) in parts {
        if args.len() > 2 && !args[2..].iter().any(|s| num(s) == p) {
            continue;
        }
        tree.path = path;
        let c = tree.file(d, p);
        c.emit(p);
        nodes += c.branches;
        leaves += c.leaves;
    }
    if args.len() == 2 {
        assert_eq!(nodes + 1, leaves);
        println!(
            "EXCLUSION budget=12 branches={nodes} leaves={leaves} parts={}",
            tree.used.len()
        );
    } else {
        println!("Partial subtree check only.");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn check(proof: &str, k: usize) {
        let cols = Columns::from([(1, vec![0, 1]), (2, vec![1, 2]), (3, vec![3])]);
        let mut tree = Tree {
            cols: &cols,
            path: BTreeMap::new(),
            used: BTreeSet::new(),
            parts: vec![],
            k,
        };
        let mut lines = proof.lines().map(String::from);
        tree.node(&mut lines, true, &mut Counts::default());
        assert!(lines.next().is_none());
    }
    #[test]
    fn exhaustive_split() {
        check("B 1\nL 2 1 3 1\nL 0 4294967295", 2);
    }
    #[test]
    #[should_panic(expected = "unproved leaf")]
    fn equality_is_insufficient() {
        check("L 0 7 2 7", 2);
    }
    #[test]
    #[should_panic(expected = "unproved leaf")]
    fn covered_rows_cannot_pay_again() {
        check("B 1\nL 0 1 2 1\nL 0 1", 2);
    }
    #[test]
    #[should_panic(expected = "truncated proof")]
    fn missing_child() {
        check("B 1\nL 2 1 3 1", 2);
    }
    #[test]
    #[should_panic]
    fn duplicate_split() {
        check("B 1\nB 1", 2);
    }
    #[test]
    #[should_panic]
    fn part_alias() {
        check("B 1\nP 1\nP 1", 2);
    }
    #[test]
    #[should_panic]
    fn duplicate_weight() {
        check("L 0 1 0 2", 1);
    }
    #[test]
    #[should_panic]
    fn out_of_range_weight() {
        check("L 0 4294967296", 1);
    }
}

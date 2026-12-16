//! Finite covering problem on exceptional negation orbits.
use super::*;
const N: usize = 13;
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug, PartialOrd, Ord, Default)]
struct Set([u64; N]);
impl Set {
    fn make(h: &[usize]) -> Self {
        let mut v = Self::default();
        for &i in h {
            v.0[i / 64] |= 1 << (i % 64)
        }
        v
    }
    fn size(self) -> usize {
        self.0.iter().map(|v| v.count_ones() as usize).sum()
    }
    fn diff(self, b: Self) -> Self {
        Self(std::array::from_fn(|i| self.0[i] & !b.0[i]))
    }
    fn empty(self) -> bool {
        self.0 == [0; N]
    }
    fn contains(self, i: usize) -> bool {
        self.0[i / 64] >> (i % 64) & 1 != 0
    }
}
struct Problem {
    cols: Vec<(usize, Set)>,
    by_row: Vec<Vec<usize>>,
    priority: Vec<usize>,
    nodes: usize,
}
impl Problem {
    fn new(cols: Vec<(usize, Set)>, n: usize) -> Self {
        let by_row = (0..n)
            .map(|i| {
                cols.iter()
                    .enumerate()
                    .filter_map(|(j, (_, m))| m.contains(i).then_some(j))
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let mut priority = (0..n).collect::<Vec<_>>();
        priority.sort_by_key(|&i| by_row[i].len());
        Self {
            cols,
            by_row,
            priority,
            nodes: 0,
        }
    }
    fn solve(&mut self, remaining: Set, k: usize) -> Option<Vec<usize>> {
        self.nodes += 1;
        if remaining.empty() {
            return Some(vec![]);
        }
        if k == 0 {
            return None;
        }
        let i = *self
            .priority
            .iter()
            .find(|&&i| remaining.contains(i))
            .unwrap();
        let mut options = vec![];
        for &j in &self.by_row[i] {
            let rem = remaining.diff(self.cols[j].1);
            if rem.empty() {
                return Some(vec![j]);
            }
            if k > 1 {
                options.push((rem.size(), j, rem))
            }
        }
        options.sort_unstable();
        let mut tried = vec![];
        for (_, j, rem) in options {
            if tried.iter().any(|a: &Set| a.diff(rem).empty()) {
                continue;
            }
            tried.push(rem);
            if let Some(mut solution) = self.solve(rem, k - 1) {
                solution.push(j);
                return Some(solution);
            }
        }
        None
    }
    fn obstruction(&mut self, full: Set, k: usize) -> Vec<usize> {
        let mut core = vec![];
        while let Some(ids) = self.solve(Set::make(&core), k) {
            let pending = ids.iter().fold(full, |r, &j| r.diff(self.cols[j].1));
            let i = *self
                .priority
                .iter()
                .find(|&&i| pending.contains(i))
                .unwrap();
            core.push(i);
        }
        for i in (0..core.len()).rev() {
            let mut trial = core.clone();
            trial.remove(i);
            if self.solve(Set::make(&trial), k).is_none() {
                core = trial
            }
        }
        core.sort_unstable();
        core
    }
}
pub(super) fn analyze(pool: &Pool, n: usize, id: usize, folder: &str) -> (Vec<usize>, Vec<usize>) {
    let full = Set::make(&(0..n).collect::<Vec<_>>());
    let mut masks = pool
        .cols
        .iter()
        .enumerate()
        .map(|(i, c)| (i, Set::make(&c.hits)))
        .collect::<Vec<_>>();
    masks.sort_by_key(|(_, m)| std::cmp::Reverse(m.size()));
    let mut used = std::collections::BTreeSet::new();
    let mut best = None;
    let mut proof = String::from("height\tminimum\tselected\tobstruction\n");
    for limit in [0, 4, 6, 8, 10, 12, 14, 16, 32] {
        let mut r = full;
        let mut cols = vec![];
        for &(i, m) in &masks {
            if pool.cols[i].h > limit {
                continue;
            }
            r = r.diff(m);
            if !cols.iter().any(|&(_, b)| m.diff(b).empty()) {
                cols.push((i, m))
            }
        }
        let mut p = Problem::new(cols, n);
        if !r.empty() {
            let i = (0..n).find(|&i| r.contains(i)).unwrap();
            writeln!(proof, "{limit}\t-1\t-\t{i}").unwrap();
            println!("LIMIT {limit} uncovered={} cols={}", r.size(), p.cols.len());
            continue;
        }
        let solution = (0..=n).find_map(|k| p.solve(full, k)).unwrap();
        let nodes = p.nodes;
        let ids = solution.iter().map(|&j| p.cols[j].0).collect::<Vec<_>>();
        used.extend(ids.iter().copied());
        let k = ids.len();
        let core = if k == 0 {
            vec![]
        } else {
            p.obstruction(full, k - 1)
        };
        let selected = ids.iter().map(|i| i + 1).collect::<Vec<_>>();
        println!("LIMIT {limit} cols={} minimum={k} solution={selected:?} core={core:?} search={nodes} extract={}",p.cols.len(),p.nodes-nodes);
        if k == 0 {
            writeln!(proof, "{limit}\t0\t-\t-").unwrap()
        } else {
            writeln!(proof, "{limit}\t{k}\t{}\t{}", list(&selected), list(&core)).unwrap();
        }
        if best.as_ref().is_none_or(|v: &Vec<usize>| v.len() > k) {
            best = Some(ids)
        }
    }
    std::fs::write(format!("{folder}/proof-{id}.tsv"), proof).unwrap();
    (best.unwrap(), used.into_iter().collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_budget_and_core() {
        let all = Set::make(&[0, 1, 2, 3, 4, 5]);
        let mut p = Problem::new(
            vec![
                (0, Set::make(&[0, 1, 2, 3])),
                (1, Set::make(&[0, 1, 4])),
                (2, Set::make(&[2, 3, 5])),
            ],
            6,
        );
        assert!(p.solve(all, 1).is_none());
        assert_eq!(p.solve(all, 2).unwrap().len(), 2);
        let core = p.obstruction(all, 1);
        assert!(p.solve(Set::make(&core), 1).is_none());
    }
}

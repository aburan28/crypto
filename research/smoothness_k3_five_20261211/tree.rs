//! Exact partition by the first permitted hitter of a missing inequality.
use super::*;
type Bits = [u64; 26];
fn choices(m: &Bits) -> impl Iterator<Item = usize> + '_ {
    m.iter().enumerate().flat_map(|(q, &word)| {
        let mut w = word;
        std::iter::from_fn(move || {
            if w == 0 {
                None
            } else {
                let i = 64 * q + w.trailing_zeros() as usize;
                w &= w - 1;
                Some(i)
            }
        })
    })
}
struct Tree {
    rows: Vec<Bits>,
    cols: Vec<Vec<u64>>,
    nodes: [usize; 6],
    early: [usize; 6],
    out: Vec<Key>,
}
impl Tree {
    fn save(&mut self, path: &[usize]) {
        let mut key: Key = path.try_into().unwrap();
        key.sort_unstable();
        self.out.push(key)
    }
    fn complete(&mut self, path: &mut Vec<usize>, mut live: Bits, slots: usize) {
        if slots == 0 {
            self.save(path);
            return;
        }
        let snapshot = live;
        for i in choices(&snapshot) {
            live[i / 64] &= !(1 << (i % 64));
            path.push(i);
            self.complete(path, live, slots - 1);
            path.pop();
        }
    }
    fn descend(&mut self, path: &mut Vec<usize>, mut live: Bits, missing: &[u64]) {
        let k = 5 - path.len();
        self.nodes[k] += 1;
        let Some(j) = missing.iter().position(|&w| w != 0) else {
            let n = self.out.len();
            self.complete(path, live, k);
            self.early[k] += self.out.len() - n;
            return;
        };
        if k == 1 {
            for (t, &word) in missing.iter().enumerate().skip(j) {
                let mut w = word;
                while w != 0 {
                    let row = &self.rows[t * 64 + w.trailing_zeros() as usize];
                    w &= w - 1;
                    let mut any = 0;
                    for i in 0..26 {
                        live[i] &= row[i];
                        any |= live[i]
                    }
                    if any == 0 {
                        return;
                    }
                }
            }
            for x in choices(&live) {
                path.push(x);
                self.save(path);
                path.pop();
            }
            return;
        }
        let pivot = self.rows[64 * j + missing[j].trailing_zeros() as usize];
        let hits = std::array::from_fn(|i| live[i] & pivot[i]);
        let mut child = vec![0; missing.len()];
        for i in choices(&hits) {
            live[i / 64] &= !(1 << (i % 64));
            for ((m, &x), &y) in child.iter_mut().zip(missing).zip(&self.cols[i]) {
                *m = x & !y
            }
            path.push(i);
            self.descend(path, live, &child);
            path.pop();
        }
    }
}
pub fn enumerate(mut filters: Vec<Vec<usize>>, n: usize) -> Vec<Key> {
    assert!(n <= 26 * 64);
    filters.sort_by_key(|f| f.len());
    let mut missing = vec![0u64; filters.len().div_ceil(64)];
    let mut rows = vec![[0u64; 26]; filters.len()];
    let mut cols = vec![vec![0u64; missing.len()]; n];
    let mut live = [0u64; 26];
    for i in 0..n {
        live[i / 64] |= 1 << (i % 64)
    }
    for (j, f) in filters.iter().enumerate() {
        missing[j / 64] |= 1 << (j % 64);
        for &i in f {
            rows[j][i / 64] |= 1 << (i % 64);
            cols[i][j / 64] |= 1 << (j % 64)
        }
    }
    let mut t = Tree {
        rows,
        cols,
        nodes: [0; 6],
        early: [0; 6],
        out: vec![],
    };
    t.descend(&mut vec![], live, &missing);
    t.out.sort_unstable();
    assert!(t.out.windows(2).all(|w| w[0] < w[1]));
    println!(
        "TREE nodes_by_slots={:?} early_completions_by_slots={:?} candidates={}",
        t.nodes,
        t.early,
        t.out.len()
    );
    t.out
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn early_cover_with_two_initial_pivots() {
        let rows = vec![vec![0, 1], vec![0, 2, 3]];
        let sets = enumerate(rows, 8);
        let mut brute: Vec<Key> = vec![];
        for m in 0u64..256 {
            if m.count_ones() == 5 && m & 3 != 0 && m & 13 != 0 {
                brute.push(
                    choices(&std::array::from_fn(|i| if i == 0 { m } else { 0 }))
                        .collect::<Vec<_>>()
                        .try_into()
                        .unwrap(),
                )
            }
        }
        brute.sort_unstable();
        assert_eq!(sets, brute);
    }
}

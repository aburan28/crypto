//! Necessary constraints on new letters for rows with a unique minimizing lift.
use super::*;

fn dot(x: V, y: V) -> i32 {
    let z = h(add(x, y)) - h(x) - h(y);
    assert_eq!(z % 2, 0);
    z / 2
}
pub fn requirements(a: &[V], p: &[V], l: &[Vec<V>]) -> Vec<Vec<usize>> {
    // Evaluate the pairing once per old atom. Each candidate is a pair.
    let parts = p.iter().map(|&d| split(d, a)).collect::<Vec<_>>();
    let mut seen = HashSet::new();
    let mut filters = vec![];
    for t in l {
        let [v] = t.as_slice() else { continue };
        for b in a.iter().copied().chain([[0; 10]]) {
            let w = add(*v, b);
            let e = dot(w, *v);
            let scores = a.iter().map(|&x| dot(x, w)).collect::<Vec<_>>();
            if e < 4 * scores.iter().copied().max().unwrap() || !seen.insert((w, e)) {
                continue;
            }
            let ids = parts
                .iter()
                .enumerate()
                .filter_map(|(i, &(j, k))| (4 * (scores[j] + scores[k]).abs() >= e).then_some(i))
                .collect();
            filters.push(ids);
        }
    }
    filters
}

struct Sieve {
    rows: Vec<Vec<u64>>,
    cols: Vec<Vec<u64>>,
}
// The order of choices partitions extensions by the first member of
// the pivot row. Earlier siblings stay forbidden until we leave this node.
impl Sieve {
    fn descend(
        &self,
        mask: &[u64],
        ban: &mut [u64],
        k: usize,
        stats: &mut [u64; 5],
        path: &mut Vec<usize>,
        visit: &mut impl FnMut(&[usize]),
    ) {
        stats[k] += 1;
        // On these finite inputs even a partial cover of the inequalities
        // with slots left never occurs. Fail closed if this changes.
        let j = mask.iter().position(|&w| w != 0).expect("premature cover");
        if k == 1 {
            let mut live = [0u64; 104];
            for (a, &b) in live.iter_mut().zip(ban.iter()) {
                *a = !b
            }
            for (t, &word) in mask.iter().enumerate().skip(j) {
                let mut bits = word;
                while bits != 0 {
                    let x = t * 64 + bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    let mut any = 0;
                    for (a, b) in live.iter_mut().zip(&self.rows[x]) {
                        *a &= *b;
                        any |= *a
                    }
                    if any == 0 {
                        return;
                    }
                }
            }
            for (t, &w) in live.iter().enumerate() {
                let mut bits = w;
                while bits != 0 {
                    let i = t * 64 + bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    path.push(i);
                    visit(path);
                    path.pop();
                    stats[0] += 1;
                }
            }
            return;
        }
        let ix = j * 64 + mask[j].trailing_zeros() as usize;
        let mut child = vec![0; mask.len()];
        let saved = ban.to_vec();
        for (t, &w) in self.rows[ix].iter().enumerate() {
            let mut bits = w & !ban[t];
            while bits != 0 {
                let i = t * 64 + bits.trailing_zeros() as usize;
                bits &= bits - 1;
                ban[t] |= 1 << (i % 64);
                for ((c, &m), &r) in child.iter_mut().zip(mask).zip(&self.cols[i]) {
                    *c = m & !r
                }
                path.push(i);
                self.descend(&child, ban, k - 1, stats, path, visit);
                path.pop();
            }
        }
        ban.copy_from_slice(&saved)
    }
}
pub fn filter(filters: &[Vec<usize>], n: usize, k: usize, mut visit: impl FnMut(&[usize])) {
    assert!(n <= 104 * 64);
    let mut order = filters
        .iter()
        .map(|x| &x[..x.partition_point(|&i| i < n)])
        .collect::<Vec<_>>();
    order.sort_by_key(|s| s.len());
    let nf = order.len();
    let mut all = vec![0u64; nf.div_ceil(64)];
    let mut rows = vec![vec![0u64; n.div_ceil(64)]; nf];
    let mut cols = vec![vec![0u64; nf.div_ceil(64)]; n];
    for (j, ids) in order.iter().enumerate() {
        all[j / 64] |= 1 << (j % 64);
        for &i in *ids {
            rows[j][i / 64] |= 1 << (i % 64);
            cols[i][j / 64] |= 1 << (j % 64)
        }
    }
    let mut stats = [0; 5];
    Sieve { rows, cols }.descend(
        &all,
        &mut vec![0; n.div_ceil(64)],
        k,
        &mut stats,
        &mut vec![],
        &mut visit,
    );
    println!(
        "FILTER rows={nf} candidates={n} k={k} shortest={} nodes_by_slots={stats:?}",
        order[0].len()
    );
}

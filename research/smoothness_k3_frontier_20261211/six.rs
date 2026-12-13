//! Every two-letter sum carries the antichain of paid supports that realize it.
use super::*;

fn supports(a: &[V], p: &[V], l: &[Vec<V>]) -> Vec<Vec<u128>> {
    assert_eq!(p.len(), 128);
    let mut letters = a.iter().map(|&x| (x, 0u128)).collect::<Vec<_>>();
    letters.push(([0; 10], 0));
    for (i, &v) in p.iter().enumerate() {
        letters.extend([(v, 1u128 << i), (neg(v), 1u128 << i)])
    }
    let mut b = HashMap::<V, Vec<u128>>::new();
    for (i, &(x, u)) in letters.iter().enumerate() {
        for &(y, v) in &letters[..=i] {
            let row = b.entry(add(x, y)).or_default();
            let m = u | v;
            if !row.iter().any(|&w| w & m == w) {
                row.retain(|&w| w & m != m);
                row.push(m);
            }
        }
    }
    println!("alphabet={} pair_keys={}", letters.len(), b.len());
    let mut rows = vec![];
    for t in l {
        let mut opts = HashSet::new();
        for &v in t {
            for (&x, f) in &b {
                if let Some(g) = b.get(&add(v, neg(x))) {
                    for u in f {
                        for w in g {
                            opts.insert(u | w);
                        }
                    }
                }
            }
        }
        let mut row: Vec<_> = opts
            .iter()
            .copied()
            .filter(|&m| {
                let mut u = m;
                while u != 0 {
                    u = (u - 1) & m;
                    if opts.contains(&u) {
                        return false;
                    }
                }
                true
            })
            .collect();
        row.sort_by_key(|&w| (w.count_ones(), w));
        assert!(!row.is_empty() && row[0] != 0);
        rows.push(row);
    }
    rows
}

fn reduces(r: &[u128], d: u128) -> bool {
    r.iter().all(|&w| w & d != 0)
}
fn indices(mask: u128) -> Vec<usize> {
    (0..128).filter(|&i| mask >> i & 1 != 0).collect()
}

pub fn classify(a: &[V], p: &[V], l: &[Vec<V>], dir: &str) -> Vec<Vec<V>> {
    let rows = supports(a, p, l);
    let mut used = 0u128;
    let mut sets = vec![0u128];
    let mut data = String::from("orbit\tremoved\n");
    // The order is a short certificate. A valid dictionary must meet each
    // group, since every word on this orbit spends a member of the group.
    for i in [26, 180, 350, 635, 670, 763, 402, 806, 4] {
        let r = &rows[i];
        let mut m = r.iter().fold(0, |x, y| x | *y) & !used;
        assert!(reduces(r, m));
        for b in indices(m) {
            let q = m ^ (1 << b);
            if reduces(r, q) {
                m = q
            }
        }
        let g = indices(m);
        writeln!(
            data,
            "{i}\t{}",
            csv(&g.iter().map(|&j| j as i32).collect::<Vec<_>>())
        )
        .unwrap();
        used |= m;
        sets = sets
            .iter()
            .flat_map(|&x| g.iter().map(move |j| x | (1u128 << j)))
            .collect();
    }
    save(dir, "groups", data);
    let mut winners = vec![];
    let mut dist = BTreeMap::<usize, usize>::new();
    let file = file("ties-4");
    let mult = file
        .lines()
        .skip(1)
        .map(|s| {
            if s.split('\t').nth(2) == Some("0") {
                1usize
            } else {
                2
            }
        })
        .collect::<Vec<_>>();
    for &d in &sets {
        if rows.iter().all(|r| r.iter().any(|&w| w & d == w)) {
            let forced = rows
                .iter()
                .zip(&mult)
                .filter(|(r, _)| !r.iter().any(|&w| w.count_ones() == 1 && w & d != 0))
                .map(|(_, x)| *x)
                .sum::<usize>();
            *dist.entry(forced).or_default() += 1;
            winners.push((forced, indices(d)));
        }
    }
    winners.sort();
    let mut data = String::from("forced_mixed\tindices\n");
    for (n, w) in &winners {
        writeln!(
            data,
            "{n}\t{}",
            csv(&w.iter().map(|&j| j as i32).collect::<Vec<_>>())
        )
        .unwrap()
    }
    save(dir, "optima", data);
    println!(
        "SIX supports={} cartesian={} winners={} forced_mixed={dist:?}",
        rows.iter().map(Vec::len).sum::<usize>(),
        sets.len(),
        winners.len()
    );
    winners
        .into_iter()
        .map(|(_, w)| w.into_iter().map(|i| p[i]).collect())
        .collect()
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn disjoint_after_overlap() {
        let r = [1 | 2, 1 | 4, 8];
        assert!(reduces(&r, 2 | 4 | 8));
        assert!(!reduces(&r, 2 | 8));
    }
}

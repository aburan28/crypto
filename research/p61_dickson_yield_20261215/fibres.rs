// Exhaust all 3,432 words. Group by the actual output first, with no join.
// Each split is stored once even if several masks chose identical letters.
use std::collections::{BTreeMap, BTreeSet};
type Triple = (u8, [usize; 3]);
fn enumerate(words: &mut Vec<[usize; 7]>, w: &mut [usize; 7], i: usize, lo: usize) {
    if i == 7 {
        words.push(*w);
        return;
    }
    for x in lo..8 {
        w[i] = x;
        enumerate(words, w, i + 1, x)
    }
}
fn splits(w: &[usize; 7]) -> BTreeSet<(Triple, [usize; 4])> {
    let mut result = BTreeSet::new();
    for m in 0..128u32 {
        if m.count_ones() != 3 {
            continue;
        }
        let mut t = vec![];
        let mut q = vec![];
        for (i, x) in w.iter().copied().enumerate() {
            if m >> i & 1 == 1 {
                t.push(x)
            } else {
                q.push(x)
            }
        }
        if q[0] / 4 != q[3] / 4 {
            continue;
        }
        let g = [0, 2, 3, 1][t.iter().filter(|&&x| x >= 4).count()];
        result.insert((
            (g, t.try_into().unwrap()),
            std::array::from_fn(|j| q[j] % 4),
        ));
    }
    assert!(!result.is_empty());
    result
}
fn test<K: Ord>(
    tag: &str,
    words: &[[usize; 7]],
    out: impl Fn(&[usize; 7]) -> K,
    check_primary: bool,
) {
    let mut by_point = BTreeMap::new();
    let mut mixed = BTreeSet::new();
    let mut first = vec![];
    let mut tuples = BTreeSet::new();
    for (id, w) in words.iter().enumerate() {
        let rows = by_point.entry(out(w)).or_insert_with(BTreeMap::new);
        let all = splits(w);
        first.push(*all.first().unwrap());
        if w[0] != w[6] {
            mixed.insert(out(w));
        }
        for pair in all {
            tuples.insert(pair.0);
            assert!(rows.insert(pair, id).is_none());
        }
    }
    assert_eq!(tuples.len(), 120);
    let ranks: BTreeMap<_, _> = tuples.iter().enumerate().map(|(i, &t)| (t, i)).collect();
    let mut receipts = vec![None; words.len()];
    let (mut lower, mut upper, mut total) = (0, 0, 0);
    for rows in by_point.values() {
        let (&(winning, _), &winner) = rows.first_key_value().unwrap();
        assert_eq!(first[winner].0, winning);
        let mut hist = BTreeMap::new();
        for &(t, _) in rows.keys() {
            *hist.entry(t).or_insert(0usize) += 1;
        }
        total += rows.len();
        let mut n = 0;
        for (&(t, q), &id) in rows {
            if first[id] != (t, q) {
                continue;
            }
            let num: usize = hist.range(..t).map(|(_, cnt)| *cnt).sum();
            let ties = hist[&t];
            let lo = num == 0 && ties == 1;
            let hi = num == 0;
            assert!(!lo || id == winner);
            assert!(hi || id != winner);
            lower += usize::from(lo);
            upper += usize::from(hi);
            n += usize::from(id == winner);
            let [i, j, k] = t.1;
            assert!(receipts[id]
                .replace(format!("{id},{id},{i},{j},{k},{},{num},{ties}", ranks[&t]))
                .is_none());
        }
        assert_eq!(n, 1);
    }
    assert_eq!(total, 8400);
    assert!(lower <= by_point.len() && by_point.len() <= upper);
    if check_primary {
        let csv = std::fs::read_to_string("tiny.csv").unwrap();
        let mut lines = csv.lines().skip(1);
        for row in receipts {
            assert_eq!(lines.next(), Some(row.unwrap().as_str()))
        }
        assert!(lines.next().is_none());
    } else {
        assert!(lower < by_point.len() && by_point.len() < upper);
    }
    println!(
        "{tag},{},{total},{lower},{},{upper},{}",
        words.len(),
        by_point.len(),
        mixed.len()
    );
}
fn main() {
    let mut words = vec![];
    enumerate(&mut words, &mut [0; 7], 0, 0);
    assert_eq!(words.len(), 3432);
    let mut a = alphabet();
    a.truncate(4);
    for i in 0..4 {
        a.push(neg(a[i]));
    }
    println!("case,words,indexed_splits,lower,support,upper,mixed");
    test(
        "curve",
        &words,
        |w| {
            let q = point_sum(&a, w).unwrap();
            (q.x, q.y)
        },
        true,
    );
    for (p, v) in [
        (59i64, [1, 3, 5, 7]),
        (73, [1, 3, 7, 9]),
        (223, [1, 5, 9, 27]),
    ] {
        assert!(7 * v[3] < p && 8 * v[3] < p);
        test(
            &format!("cyclic{p}"),
            &words,
            |w| {
                let y = w
                    .iter()
                    .map(|&x| if x < 4 { v[x] } else { -v[x - 4] })
                    .sum::<i64>()
                    .rem_euclid(p);
                assert_ne!(y, 0);
                y
            },
            false,
        );
    }
}

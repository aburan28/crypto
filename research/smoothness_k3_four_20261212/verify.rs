//! Exact conditional lower bound on the full slot universe. No LP input.
use std::{
    collections::BTreeSet,
    io::{BufWriter, Write},
};
const START: usize = 15504;
const END: usize = 31792;
const N: usize = 2137;
fn parse(s: &str) -> usize {
    s.parse().unwrap()
}
fn legal(j: usize) -> bool {
    (START..END).contains(&j)
}
fn hits(row: &[usize], a: usize, b: usize) -> bool {
    row.binary_search(&a).is_ok() || row.binary_search(&b).is_ok()
}
fn charge(rows: &[Vec<usize>], w: &[u64], a: usize, b: usize) -> (usize, u64, u64, usize) {
    let mut load = vec![0u64; END];
    let (mut demand, mut count, mut adds) = (0, 0, 0);
    for (r, &v) in rows.iter().zip(w) {
        if r.is_empty() || hits(r, a, b) {
            continue;
        }
        demand += v;
        count += 1;
        for &j in r {
            load[j] += v;
            adds += 1;
        }
    }
    assert_eq!((load[a], load[b]), (0, 0));
    (count, demand, *load[START..].iter().max().unwrap(), adds)
}
fn main() {
    let d = std::env::args().nth(1).unwrap();
    let pool = std::fs::read_to_string(format!("{d}/top/pool-4.tsv")).unwrap();
    assert!(pool
        .lines()
        .skip(1)
        .map(|l| parse(l.split_once('\t').unwrap().0))
        .eq(START..END));
    let weights = std::fs::read_to_string("records/weights")
        .unwrap()
        .lines()
        .map(|s| u64::from(s.parse::<u32>().unwrap()))
        .collect::<Vec<_>>();
    let rows = std::fs::read_to_string(format!("{d}/projection.tsv"))
        .unwrap()
        .lines()
        .enumerate()
        .map(|(i, l)| {
            let (id, r) = l.split_once('\t').unwrap();
            assert_eq!(parse(id), i + 1);
            let v = r
                .split(',')
                .filter(|x| !x.is_empty())
                .map(parse)
                .collect::<Vec<_>>();
            assert!(v.windows(2).all(|x| x[0] < x[1]) && v.iter().all(|&j| legal(j)));
            v
        })
        .collect::<Vec<_>>();
    assert_eq!((rows.len(), weights.len()), (N, N));
    let mut forced = vec![];
    let mut kinds = [0; 2];
    let mut used = BTreeSet::new();
    let raw = std::fs::read_to_string(format!("{d}/top/support-4.tsv")).unwrap();
    assert_eq!(raw.lines().count(), N + 1);
    for (i, l) in raw.lines().skip(1).enumerate() {
        let fields = l.split('\t').collect::<Vec<_>>();
        assert_eq!(parse(fields[0]), i + 1);
        let mut supports = BTreeSet::new();
        for s in fields[2].split(';') {
            let edge = s.split(',').map(parse).collect::<Vec<_>>();
            assert!((1..=2).contains(&edge.len()) && edge.iter().all(|&j| legal(j)));
            kinds[edge.len() - 1] += 1;
            let (a, b) = (edge[0], *edge.last().unwrap());
            used.extend([a, b]);
            if rows[i].is_empty() {
                assert!(a < b && supports.insert((a, b)));
            } else {
                assert!(hits(&rows[i], a, b));
            }
        }
        if rows[i].is_empty() {
            assert_eq!(weights[i], 0);
            forced.push((i + 1, supports));
        }
    }
    assert_eq!(kinds, [386926, 356240]);
    assert_eq!(forced.len(), 2);
    assert_eq!((forced[0].0, forced[1].0), (277, 934));
    assert_eq!(forced[0].1, forced[1].1);
    assert_eq!(forced[0].1.len(), 176);
    println!(
        "CHECK rows={N} singles={} joint={} unused={} forced=176",
        kinds[0],
        kinds[1],
        END - START - used.len()
    );
    let mut table = BufWriter::new(std::fs::File::create(format!("{d}/branches.tsv")).unwrap());
    writeln!(table, "a\tb\tresidual\tdemand\tmaximum\tbound\tsurplus").unwrap();
    let mut hist = std::collections::BTreeMap::new();
    let mut ops = 0;
    let mut margin = u64::MAX;
    for &(a, b) in &forced[0].1 {
        let (r, total, max, n) = charge(&rows, &weights, a, b);
        assert!(max > 0 && total > 22 * max);
        let value = 2 + total.div_ceil(max);
        margin = margin.min(total - 22 * max);
        ops += n;
        *hist.entry(value).or_insert(0usize) += 1;
        writeln!(
            table,
            "{a}\t{b}\t{r}\t{total}\t{max}\t{value}\t{}",
            total - 22 * max
        )
        .unwrap();
    }
    table.flush().unwrap();
    println!("LOWER bounds={hist:?} min_surplus={margin} additions={ops}");
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn overlap_and_forced_payment() {
        let a = START;
        let b = a + 1;
        let c = b + 1;
        let rows = [vec![], vec![a, b, c], vec![c], vec![b, c]];
        assert_eq!(charge(&rows, &[0, 3, 7, 8], a, b), (1, 7, 7, 1));
        assert_eq!(charge(&rows, &[0, 3, 7, 8], a, c), (0, 0, 0, 0));
    }
    #[test]
    fn one_endpoint_is_enough() {
        let r = [START, START + 2];
        assert!(hits(&r, START + 1, START + 2));
        assert!(!hits(&r, START + 1, START + 3));
    }
}

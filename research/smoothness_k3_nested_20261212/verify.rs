//! Independent verifier. Every charged constraint must hit every original support.
mod disjunction;

#[path = "../smoothness_k3_joint_20261212/subsets.rs"]
mod subsets;
use std::collections::BTreeSet;

type Edge = (usize, usize);
type Row = Vec<Edge>;
const FIRST: usize = 15504;
const END: usize = 31792;
fn num(x: &str) -> usize {
    x.parse().unwrap()
}
fn read(p: String) -> String {
    std::fs::read_to_string(p).unwrap()
}
fn load(d: &str) -> Vec<Row> {
    let pool = read(format!("{d}/top/pool-4.tsv"));
    assert!(pool
        .lines()
        .skip(1)
        .map(|l| num(l.split_once('\t').unwrap().0))
        .eq(FIRST..END));
    let mut kinds = [0usize; 2];
    let mut used = BTreeSet::new();
    let mut rows = vec![];
    for l in read(format!("{d}/top/support-4.tsv")).lines().skip(1) {
        let mut r = l.split('\t');
        assert_eq!(num(r.next().unwrap()), rows.len() + 1);
        let mut row = vec![];
        for word in r.nth(1).unwrap().split(';') {
            let (a, b) = if let Some((s, t)) = word.split_once(',') {
                let (a, b) = (num(s), num(t));
                assert!(a < b);
                (a, b)
            } else {
                let a = num(word);
                (a, a)
            };
            assert!(a >= FIRST && b < END);
            used.extend([a, b]);
            kinds[usize::from(a != b)] += 1;
            row.push((a, b));
        }
        assert!(!row.is_empty());
        rows.push(row);
    }
    assert_eq!(rows.len(), 2137);
    assert_eq!(kinds, [386926, 356240]);
    assert_eq!(rows[276], rows[933]);
    let pairs = &rows[276];
    assert_eq!(pairs.len(), 176);
    assert!(pairs.iter().all(|(a, b)| a != b));
    assert_eq!(pairs.iter().collect::<BTreeSet<_>>().len(), 176);
    println!(
        "SUPPORTS rows={} single={} joint={} unused={}",
        rows.len(),
        kinds[0],
        kinds[1],
        END - FIRST - used.len()
    );
    rows
}
fn unpack(r: &[Edge], s: &str) -> BTreeSet<usize> {
    let mut list = BTreeSet::new();
    let mut bits = s.chars().flat_map(|c| {
        let v = c.to_digit(16).unwrap();
        (0..4).map(move |i| (v >> i) & 1)
    });
    for &(a, b) in r {
        let j = if a == b || bits.next().expect("missing bit") == 0 {
            a
        } else {
            b
        };
        list.insert(j);
    }
    let pad = bits.collect::<Vec<_>>();
    assert!(pad.len() < 4 && pad.iter().all(|&b| b == 0));
    assert!(r.iter().all(|(a, b)| list.contains(a) || list.contains(b)));
    list
}
fn main() {
    let d = std::env::args().nth(1).unwrap();
    let rows = load(&d);
    let (universe, live) = subsets::inspect(&d, &rows);
    let seeds = read(format!("{d}/cores"))
        .lines()
        .map(|line| {
            line.split_whitespace()
                .take(25)
                .map(num)
                .collect::<BTreeSet<_>>()
        })
        .collect::<Vec<_>>();
    assert!(seeds.len() == 6 && seeds.iter().all(|v| v.len() == 25));
    let (a, b) = rows[276][15];
    assert!(seeds.iter().all(|v| v.contains(&a) && v.contains(&b)));
    let common = seeds[0]
        .iter()
        .copied()
        .filter(|&j| j != a && j != b && seeds.iter().all(|v| v.contains(&j)))
        .collect::<Vec<_>>();
    assert_eq!(common.len(), 17);
    assert!(common.iter().all(|j| !universe.contains(j)));
    std::fs::write(
        format!("{d}/shared"),
        common.iter().map(|j| format!("{j}\n")).collect::<String>(),
    )
    .unwrap();
    disjunction::check(&d, &rows, &universe, &live, &common);
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn shared_endpoint() {
        assert_eq!(unpack(&[(1, 2), (2, 3), (2, 2)], "1"), BTreeSet::from([2]));
    }
    #[test]
    #[should_panic]
    fn truncation() {
        unpack(&[(1, 2)], "");
    }
    #[test]
    #[should_panic]
    fn bad_padding() {
        unpack(&[(1, 2)], "2");
    }
    #[test]
    #[should_panic]
    fn trailing() {
        unpack(&[(1, 2)], "00");
    }
}

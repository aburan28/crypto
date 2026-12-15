//! Independent verifier. Every charged constraint must hit every original support.
mod disjunction;
mod subsets;
use std::collections::{BTreeMap, BTreeSet};
use std::io::{BufWriter, Write};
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
    disjunction::check(&d, &rows, &universe, &live);
    let pairs = &rows[276];
    let mut tested = BTreeSet::new();
    let mut log = BufWriter::new(std::fs::File::create(format!("{d}/branches.tsv")).unwrap());
    writeln!(log, "index0\ta\tb\tgroup\tremaining\tmax_free\tsurplus").unwrap();
    for group in 0..2 {
        let mut all = 0u64;
        let mut load = vec![0u64; END];
        let mut paid = [0u64; 176];
        let mut hist = BTreeMap::new();
        let (mut checks, mut additions, mut terms) = (0usize, 0usize, 0usize);
        for line in read(format!("records/proof-{group}")).lines() {
            let mut fields = line.split_whitespace();
            let r = num(fields.next().unwrap());
            assert!((1..=rows.len()).contains(&r) && r != 277 && r != 934);
            let w = u64::from(fields.next().unwrap().parse::<u32>().unwrap());
            assert!(w > 0);
            let set = unpack(&rows[r - 1], fields.next().unwrap_or(""));
            assert!(fields.next().is_none());
            terms += 1;
            assert!(terms <= 4096);
            all += w;
            *hist.entry(r).or_insert(0usize) += 1;
            checks += rows[r - 1].len();
            additions += set.len();
            for &j in &set {
                load[j] += w;
            }
            for (i, &(a, b)) in pairs.iter().enumerate() {
                if set.contains(&a) || set.contains(&b) {
                    paid[i] += w;
                }
            }
        }
        let cap = *load[FIRST..].iter().max().unwrap();
        assert!(cap > 0);
        let mut margin = u64::MAX;
        for i in (group..176).step_by(2) {
            let (a, b) = pairs[i];
            assert!(tested.insert((a, b)));
            let remaining = all - paid[i];
            assert!(remaining > 23 * cap);
            let surplus = remaining - 23 * cap;
            writeln!(log, "{i}\t{a}\t{b}\t{group}\t{remaining}\t{cap}\t{surplus}").unwrap();
            margin = margin.min(surplus);
        }
        println!("GROUP {group} terms={terms} targets={} checks={checks} loads={additions} total={all} cap={cap} margin={margin}",hist.len());
    }
    log.flush().unwrap();
    assert_eq!(tested.len(), 176);
    println!("EXCLUSION pairs=176 budget=25 lower=26");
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

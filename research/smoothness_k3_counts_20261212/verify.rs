//! Reconstruct the finite model and check a complete pair of count partitions.
mod boundary;
#[path = "../smoothness_k3_partition_20261212/disjunction.rs"]
mod disjunction;
mod families;
mod forest;
#[path = "../smoothness_k3_joint_20261212/subsets.rs"]
mod subsets;
mod thirds;
use std::collections::BTreeSet;
type Edge = (usize, usize);
type Row = Vec<Edge>;
const FIRST: usize = 15504;
const END: usize = 31792;
fn read(s: String) -> String {
    std::fs::read_to_string(s).unwrap()
}
fn num(s: &str) -> usize {
    s.parse().unwrap()
}

// Each nibble stores four joint choices, low bit first. Repeated endpoints
// contribute only once to a projected list.
fn unpack(row: &[Edge], s: &str) -> BTreeSet<usize> {
    let mut j = 0usize;
    let mut list = BTreeSet::new();
    let mut nibble = 0;
    for &(a, b) in row {
        if a == b {
            list.insert(a);
            continue;
        }
        if j % 4 == 0 {
            nibble = char::from(s.as_bytes()[j / 4]).to_digit(16).unwrap();
        }
        list.insert(if nibble & 1 == 0 { a } else { b });
        nibble >>= 1;
        j += 1;
    }
    assert_eq!(s.len(), j.div_ceil(4));
    assert_eq!(nibble, 0);
    assert!(row
        .iter()
        .all(|(a, b)| list.contains(a) || list.contains(b)));
    list
}
fn main() {
    let d = std::env::args().nth(1).unwrap();
    let mut zero = vec![false; FIRST];
    for l in read(format!("{d}/top/pool-4.tsv")).lines().skip(1) {
        let (i, v) = l.split_once('\t').unwrap();
        assert_eq!(num(i), zero.len());
        zero.push(v.split(',').nth(8).unwrap().parse::<i32>().unwrap() == 0);
    }
    assert_eq!(zero.len(), END);
    assert_eq!(zero.iter().filter(|&&v| v).count(), 8640);
    let mut rows = vec![];
    let mut counts = [0; 2];
    for l in read(format!("{d}/top/support-4.tsv")).lines().skip(1) {
        let mut fields = l.split('\t');
        assert_eq!(num(fields.next().unwrap()), 1 + rows.len());
        let row = fields
            .nth(1)
            .unwrap()
            .split(';')
            .map(|s| {
                let (a, b) = s
                    .split_once(',')
                    .map(|(u, v)| {
                        let e = (num(u), num(v));
                        assert!(e.0 < e.1);
                        e
                    })
                    .unwrap_or_else(|| (num(s), num(s)));
                assert!(a >= FIRST && b < END);
                counts[usize::from(a != b)] += 1;
                (a, b)
            })
            .collect::<Row>();
        assert!(!row.is_empty());
        rows.push(row);
    }
    assert_eq!(rows.len(), 2137);
    assert_eq!(counts, [386926, 356240]);
    assert_eq!(rows[276], rows[933]);
    let mut endpoints = BTreeSet::new();
    assert_eq!(rows[276].len(), 176);
    for &(a, b) in &rows[276] {
        assert!(endpoints.insert(a) && endpoints.insert(b));
    }
    let (universe, live) = subsets::inspect(&d, &rows);
    families::check(&d, &rows, &universe, &live);
    let thresholds = match std::env::args().nth(2).as_deref() {
        Some("adjacent") => [11, 22],
        None | Some("boundary") => {
            boundary::check(&d, &rows, &universe, &live, &zero);
            return forest::check(&d, &rows, &universe, &live, &zero);
        }
        Some("regression") => [12, 23],
        _ => panic!("unknown run"),
    };
    for t in thresholds {
        disjunction::check(&d, &rows, &universe, &live, t, &zero, &[]);
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reuse() {
        assert_eq!(unpack(&[(1, 2), (2, 2), (2, 3)], "1"), BTreeSet::from([2]));
    }
    #[test]
    #[should_panic]
    fn truncated() {
        unpack(&[(1, 2)], "");
    }
    #[test]
    #[should_panic]
    fn padding() {
        unpack(&[(1, 2)], "3");
    }
    #[test]
    #[should_panic]
    fn trailing() {
        unpack(&[(1, 2)], "00");
    }
}

//! Collapse the five-letter certificate lists into the complete joint grid.
use std::collections::BTreeSet;
use std::fmt::Write;
type Cost = (usize, usize);
fn parse(s: &str) -> Vec<Cost> {
    s.split(';')
        .filter(|&w| w != "-")
        .map(|w| {
            let mut r = w.split(',').map(|j| j.parse().unwrap());
            (r.next().unwrap(), r.next().unwrap())
        })
        .collect()
}
fn main() {
    let out = std::env::args().nth(1).unwrap();
    let mut axes = [BTreeSet::from([0]), BTreeSet::from([0])];
    let mut cases = vec![];
    for id in [4, 5, 7, 8] {
        let input = |name: &str| std::fs::read_to_string(format!("{out}/{name}-{id}.tsv")).unwrap();
        for row in input("sizes").lines().skip(1) {
            let f = row
                .split('\t')
                .map(|s| s.parse::<usize>().unwrap())
                .collect::<Vec<_>>();
            axes[f[0] - 2].insert(f[1]);
        }
        let mut points = String::from("s\tx\ty\theight\tmixed\tdouble\tpareto\n");
        let mut labels = String::from("s\tx\ty\tlabels\n");
        let ties = input("ties");
        let mut it = ties.lines().skip(1);
        for row in input("answers").lines().skip(1) {
            let r = row.split('\t').collect::<Vec<_>>();
            let tied = it.next().unwrap().split('\t').collect::<Vec<_>>();
            assert_eq!(r[..3], tied[..3]);
            if r[4] != "5" {
                continue;
            }
            cases.push((
                id,
                if r[2] == "0" { 1 } else { 2 },
                parse(r[6]),
                parse(r[7]),
            ));
            writeln!(points, "{}\t{}", r[..4].join("\t"), r[6..9].join("\t")).unwrap();
            writeln!(labels, "{}", tied.join("\t")).unwrap();
        }
        assert!(it.next().is_none());
        std::fs::write(format!("{out}/five-{id}.tsv"), points).unwrap();
        std::fs::write(format!("{out}/lifts-{id}.tsv"), labels).unwrap();
    }
    let mut grid = String::from("fixture\tP\tT\tneither\tmixed_only\tdouble_only\tboth\n");
    for id in [4, 5, 7, 8, 0] {
        for &p in &axes[0] {
            for &t in &axes[1] {
                let pass = |w: &[Cost]| usize::from(w.iter().any(|&(u, v)| u <= p && v <= t));
                let mut a = [0usize; 4];
                for (k, n, mixed, double) in &cases {
                    if id == 0 || *k == id {
                        a[pass(mixed) + 2 * pass(double)] += n
                    }
                }
                writeln!(
                    grid,
                    "{id}\t{p}\t{t}\t{}\t{}\t{}\t{}",
                    a[0], a[1], a[2], a[3]
                )
                .unwrap();
            }
        }
    }
    std::fs::write(format!("{out}/grid.tsv"), grid).unwrap();
}

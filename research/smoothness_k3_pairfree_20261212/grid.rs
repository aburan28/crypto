//! Reconcile the two boundary projections before emitting the full grid.
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;
fn table(path: &str) -> Vec<Vec<usize>> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .skip(1)
        .map(|s| s.split('\t').map(|v| v.parse().unwrap()).collect())
        .collect()
}
fn main() {
    let out = std::env::args().nth(1).unwrap();
    let prior = "../smoothness_k3_triples_20261211/records";
    let mut sizes = BTreeMap::new();
    let mut ps = BTreeSet::from([0]);
    let mut ts = BTreeSet::from([0]);
    let mut joint = BTreeMap::new();
    let mut all = vec![];
    for id in [4, 5, 7, 8] {
        let data = table(&format!("{out}/joint-{id}.tsv"));
        all.extend(data.clone());
        joint.insert(id, data);
        let pool = table(&format!("{prior}/sizes-{id}.tsv"));
        for v in &pool {
            if v[0] == 2 {
                ps.insert(v[1]);
            } else {
                assert_eq!(v[0], 3);
                ts.insert(v[1]);
            }
        }
        sizes.insert(id, pool);
    }
    joint.insert(0, all);
    assert_eq!(
        ps.iter().copied().collect::<Vec<_>>(),
        [0, 6, 8, 10, 12, 14, 16, 32]
    );
    let mut grid =
        String::from("id\tP\tT\tmiss3\tmiss4\tmiss5\tdouble3\tdouble4\tdouble5\tpairs\ttriples\n");
    let mut frontier = String::from("id\tP\tT\tpairs\ttriples\n");
    let mut old = table(&format!("{prior}/grid.tsv"))
        .into_iter()
        .map(|r| ((r[0], r[1], r[2]), r[3]))
        .collect::<BTreeMap<_, _>>();
    for (id, rows) in joint {
        let mut best = usize::MAX;
        let mut boundary = if id == 0 {
            vec![]
        } else {
            table(&format!(
                "../smoothness_k3_two_20261211/records/counts-{id}.tsv"
            ))
        };
        for (i, &p) in ps.iter().enumerate() {
            for &t in &ts {
                let mut miss = [0; 3];
                let mut doubles = [0; 3];
                for r in &rows {
                    let k = r[0] - 3;
                    if r[2 + i] > t {
                        miss[k] += r[10];
                    } else if p == 0 && r[1] > t {
                        doubles[k] += r[10];
                    }
                }
                assert_eq!(old.remove(&(id, p, t)), Some(miss[2]));
                if t == 0 && boundary.first().is_some_and(|r| r[0] == p) {
                    assert_eq!(boundary.remove(0)[3..], miss);
                }
                let mut count = [0; 2];
                for (&surface, pool) in &sizes {
                    if id == 0 || surface == id {
                        for r in pool {
                            let k = r[0] - 2;
                            if r[1] <= [p, t][k] {
                                count[k] += r[2];
                            }
                        }
                    }
                }
                let [a, b, c] = miss;
                let [x, y, z] = doubles;
                let [m, n] = count;
                let forced = if p == 0 {
                    format!("{x}\t{y}\t{z}")
                } else {
                    "-\t-\t-".into()
                };
                writeln!(grid, "{id}\t{p}\t{t}\t{a}\t{b}\t{c}\t{forced}\t{m}\t{n}").unwrap();
                if a + b + c == 0 && t < best {
                    writeln!(frontier, "{id}\t{p}\t{t}\t{m}\t{n}").unwrap();
                    best = t;
                }
            }
        }
        assert!(boundary.is_empty() && best != usize::MAX);
    }
    assert!(old.is_empty());
    std::fs::write(format!("{out}/grid.tsv"), grid).unwrap();
    std::fs::write(format!("{out}/frontier.tsv"), frontier).unwrap();
}

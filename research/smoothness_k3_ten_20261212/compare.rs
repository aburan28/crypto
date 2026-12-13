//! Compare the old and new four-mixed ledgers without reassigning old proofs.
use std::collections::BTreeSet;
fn read(path: &str) -> Vec<Vec<String>> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| l.split('\t').map(str::to_owned).collect())
        .collect()
}
fn main() {
    let prior = read("base/11-packing.tsv");
    let previous = read("base/11-cases.tsv");
    let mut old = BTreeSet::new();
    let mut best = i64::MIN;
    for row in &previous {
        if row[0] != "4" || row[4] == "inactive" {
            continue;
        }
        assert_eq!(row[4], "*");
        assert!(old.insert(row[1].clone()));
        let p = &prior[row[5].parse::<usize>().unwrap()];
        assert_eq!(p[0], row[5]);
        assert_eq!(p[1], "4");
        // The nonzero demand loses one gamma. Charges and budget stay fixed.
        let diff = row[7].parse::<i64>().unwrap() - p[3].parse::<i64>().unwrap();
        best = best.max(diff);
    }
    assert_eq!(old.len(), 130);
    assert!(best <= 0);
    println!("PRIOR assigned={} best_margin_at_ten={best}", old.len());
    // A positive surplus after paying one gamma is already sufficient
    // at ten. Credit only complete root exclusions here.
    let mut roots = BTreeSet::new();
    for r in &previous {
        if r[0] != "5" || r[4] != "*" {
            continue;
        }
        let id = r[5].parse::<usize>().unwrap();
        let rec = &prior[id];
        assert_eq!(rec[0], r[5]);
        assert_eq!(rec[1], "5");
        let diff = r[7].parse::<i64>().unwrap() - rec[3].parse::<i64>().unwrap();
        if diff > 0 {
            let q = r[1].parse::<usize>().unwrap();
            assert!(roots.insert(q));
            println!(
                "LARGER_AT_TEN q={q} pair={},{} prior_proof={id} surplus={diff}",
                r[2], r[3]
            );
        }
    }
    assert_eq!(roots, BTreeSet::from([0, 9, 63, 136, 153]));
    if std::env::args().nth(1).as_deref() == Some("--prior") {
        return;
    }
    let cases = read("10-cases.tsv");
    let packing = read("10-packing.tsv");
    let mut seen = BTreeSet::new();
    let mut plain = BTreeSet::new();
    let mut used = BTreeSet::new();
    let mut depth = 0;
    let mut least = i64::MAX;
    let mut leaves = 0;
    for row in &cases {
        if row[0] != "4" || row[4] == "inactive" {
            continue;
        }
        seen.insert(row[1].clone());
        if row[4] == "*" {
            plain.insert(row[1].clone());
        } else {
            depth = depth.max(row[4].split(',').count());
        }
        let id = row[5].parse::<usize>().unwrap();
        used.insert(id);
        assert_eq!(packing[id][0], row[5]);
        assert_eq!(packing[id][1], "4");
        least = least.min(row[7].parse::<i64>().unwrap());
        assert!(row[8].parse::<i64>().unwrap() <= 0);
        leaves += 1;
    }
    assert_eq!(seen, old);
    assert!(least > 0);
    let mut counts = [0u64; 4];
    let mut proofs = 0;
    for row in &packing {
        if row[1] != "4" {
            continue;
        }
        proofs += 1;
        for (x, s) in counts.iter_mut().zip(&row[4..8]) {
            *x += s.parse::<u64>().unwrap();
        }
    }
    println!("FOUR roots={} splits={} depth={depth} leaves={leaves} min_surplus={least} unrounded_positive=0",plain.len(),seen.len()-plain.len());
    println!(
        "WORK proofs={proofs} used={} terms={} triples={} checks={} loads={}",
        used.len(),
        counts[0],
        counts[1],
        counts[2],
        counts[3]
    );
    // The larger mixed case must be identical to its prior ledger
    // after adjusting the proof IDs for the new four-mixed prefix.
    let larger = |rows: Vec<Vec<String>>, offset: usize| {
        rows.into_iter()
            .filter(|r| r[0] == "5")
            .map(|mut r| {
                r[5] = (r[5].parse::<usize>().unwrap() - offset).to_string();
                r
            })
            .collect::<Vec<_>>()
    };
    let stable = larger(previous, prior.iter().filter(|v| v[1] == "4").count());
    assert_eq!(larger(cases, proofs), stable);
    println!("LARGER unchanged_leaves={}", stable.len());
}

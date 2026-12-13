//! Integer packing, split by the number of selected mixed-row classes.
use super::{num, read, unpack, Row, END, FIRST};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
type Path = Vec<i32>;
fn complete(paths: &[&[i32]]) -> bool {
    if paths.iter().any(|p| p.is_empty()) {
        return true;
    }
    let Some(first) = paths.first() else {
        return false;
    };
    let j = first[0].abs();
    if paths.iter().any(|p| p[0].abs() != j) {
        return false;
    }
    [-j, j].iter().all(|&v| {
        complete(
            &paths
                .iter()
                .filter_map(|p| (p[0] == v).then_some(&p[1..]))
                .collect::<Vec<_>>(),
        )
    })
}
pub(super) fn check(d: &str, rows: &[Row], universe: &BTreeSet<usize>, live: &BTreeSet<usize>) {
    let pairs = &rows[276];
    let mut proofs = BTreeMap::<(usize, usize), BTreeMap<Path, (usize, i64, i64)>>::new();
    let mut catalog = std::fs::File::create(format!("{d}/packing.tsv")).unwrap();
    writeln!(
        catalog,
        "proof\tcase\tcoefficient\tterms\tchecks\tloads\tcap"
    )
    .unwrap();
    let data = read(format!("{d}/packing"));
    let mut totals = [0usize; 4];
    for (id, record) in data.split_terminator("\n\n").enumerate() {
        let mut lines = record.lines();
        let mut head = lines.next().unwrap().split_whitespace();
        let k = match head.next().unwrap() {
            "2" => 4,
            "4" => 5,
            _ => panic!("unknown case"),
        };
        let coefficient = i64::from(head.next().unwrap().parse::<i32>().unwrap());
        assert!(k == 4 || coefficient >= 0);
        let branch = head.next().map(num);
        let path = head.map(|s| s.parse::<i32>().unwrap()).collect::<Path>();
        assert!(path.len() <= 24);
        let mut assigned = BTreeSet::new();
        let mut inc = vec![];
        for &v in &path {
            let j = v.unsigned_abs() as usize;
            assert!((FIRST..END).contains(&j) && assigned.insert(j));
            let (a, b) = pairs[branch.unwrap()];
            assert!(a != j && b != j && k == 5);
            if v > 0 {
                inc.push(j);
            }
        }
        let eligible = |j: usize| k == 5 || !universe.contains(&j) || live.contains(&j);
        let mut total = k as i64 * coefficient;
        let mut weights = vec![0i64; END];
        let mut paid = [0i64; 176];
        for &j in universe {
            weights[j] = coefficient;
        }
        let (mut terms, mut checks, mut loads) = (0, 0, 0);
        for l in lines {
            let mut f = l.split_whitespace();
            let i = num(f.next().unwrap());
            assert!((1..=rows.len()).contains(&i) && i != 277 && i != 934);
            let w = i64::from(f.next().unwrap().parse::<u32>().unwrap());
            assert!(w > 0);
            let list = unpack(&rows[i - 1], f.next().unwrap_or(""));
            assert!(f.next().is_none());
            terms += 1;
            assert!(terms <= 4096);
            checks += rows[i - 1].len();
            loads += list.len();
            total += w;
            for &j in &list {
                weights[j] += w;
            }
            let forced = inc.iter().any(|j| list.contains(j));
            for (t, &(a, b)) in pairs.iter().enumerate() {
                if forced || list.contains(&a) || list.contains(&b) {
                    paid[t] += w;
                }
            }
        }
        let cap = (FIRST..END)
            .filter(|&j| eligible(j) && !assigned.contains(&j))
            .map(|j| weights[j])
            .max()
            .unwrap();
        assert!(cap > 0);
        let mut hits = 0;
        for (t, &(a, b)) in pairs.iter().enumerate() {
            if !eligible(a) || !eligible(b) || branch.is_some_and(|q| q != t) {
                continue;
            }
            let fixed = [a, b]
                .iter()
                .chain(&inc)
                .filter(|j| universe.contains(j))
                .count();
            let rem = total - paid[t] - coefficient * fixed as i64;
            let margin = rem - (24 - inc.len()) as i64 * cap;
            if margin > 0 {
                hits += 1;
                proofs
                    .entry((k, t))
                    .or_default()
                    .entry(path.clone())
                    .or_insert((id, rem, margin));
            }
        }
        assert!(hits > 0, "empty proof {id}");
        writeln!(
            catalog,
            "{id}\t{k}\t{coefficient}\t{terms}\t{checks}\t{loads}\t{cap}"
        )
        .unwrap();
        totals[0] += 1;
        totals[1] += terms;
        totals[2] += checks;
        totals[3] += loads;
    }
    let mut log = std::fs::File::create(format!("{d}/cases.tsv")).unwrap();
    writeln!(log, "case\tindex0\ta\tb\tpath\tproof\tremaining\tsurplus").unwrap();
    let (mut impossible, mut leaves, mut gap) = (0, 0, i64::MAX);
    for k in [4, 5] {
        for (t, &(a, b)) in pairs.iter().enumerate() {
            if k == 4
                && [a, b]
                    .iter()
                    .any(|j| universe.contains(j) && !live.contains(j))
            {
                impossible += 1;
                writeln!(log, "4\t{t}\t{a}\t{b}\tinactive\t-\t-\t-").unwrap();
                continue;
            }
            let paths = proofs
                .get(&(k, t))
                .unwrap_or_else(|| panic!("uncovered case {k} pair {t}"));
            assert!(
                complete(&paths.keys().map(|p| p.as_slice()).collect::<Vec<_>>()),
                "incomplete case {k} pair {t}"
            );
            for (p, (id, rem, margin)) in paths {
                let path = if p.is_empty() {
                    "*".to_string()
                } else {
                    p.iter().map(i32::to_string).collect::<Vec<_>>().join(",")
                };
                writeln!(log, "{k}\t{t}\t{a}\t{b}\t{path}\t{id}\t{rem}\t{margin}").unwrap();
                leaves += 1;
                gap = gap.min(*margin);
            }
        }
    }
    let [files, terms, checks, loads] = totals;
    println!("PACKING proofs={files} terms={terms} checks={checks} loads={loads}");
    println!(
        "SPLIT pairs=176 cases=352 inactive={impossible} leaves={leaves} min_margin={gap} lower=27"
    );
}
#[test]
fn partitions() {
    assert!(!complete(&[&[1]]));
    assert!(!complete(&[&[1], &[-2]]));
    assert!(!complete(&[&[1, 2], &[-1]]));
    assert!(complete(&[&[1, 2], &[1, -2], &[-1]]));
}

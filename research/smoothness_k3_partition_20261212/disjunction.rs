//! Integer packing, split by the number of selected mixed-row classes.
use super::{num, read, unpack, Row, END, FIRST};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
type Path = Vec<i32>;
// Pick one complete subtree when several proofs apply to the same pair.
fn partition(paths: &[&[i32]]) -> Option<Vec<Path>> {
    if paths.iter().any(|p| p.is_empty()) {
        return Some(vec![vec![]]);
    }
    for j in paths.iter().map(|p| p[0].abs()).collect::<BTreeSet<_>>() {
        let mut out = vec![];
        let mut good = true;
        for v in [-j, j] {
            let sub = paths
                .iter()
                .filter_map(|p| (p[0] == v).then_some(&p[1..]))
                .collect::<Vec<_>>();
            if let Some(nodes) = partition(&sub) {
                for mut path in nodes {
                    path.insert(0, v);
                    out.push(path);
                }
            } else {
                good = false;
                break;
            }
        }
        if good {
            return Some(out);
        }
    }
    None
}
fn half_up(n: usize) -> i64 {
    ((n + 1) / 2) as i64
}
fn weights_count(
    j: usize,
    u: &BTreeSet<usize>,
    zero: &[bool],
    threshold: usize,
    c: i64,
    g: i64,
) -> i64 {
    c * i64::from(u.contains(&j)) + g * i64::from(zero[j] == (threshold >= 16))
}
pub(super) fn check(
    d: &str,
    rows: &[Row],
    universe: &BTreeSet<usize>,
    live: &BTreeSet<usize>,
    threshold: usize,
    zero: &[bool],
    fixed_set: &[usize],
) {
    let repair = threshold == 0;
    assert_eq!(repair, !fixed_set.is_empty());
    let prefix = format!("{threshold}-");
    let budget = if repair { 31 } else { 26 };
    let pairs = &rows[276];
    let mut proofs = BTreeMap::<(usize, usize), BTreeMap<Path, (usize, i64, i64, i64)>>::new();
    let mut catalog = std::fs::File::create(format!("{d}/{prefix}packing.tsv")).unwrap();
    writeln!(
        catalog,
        "proof\tcase\tcoefficient\tgamma\tterms\ttriples\tchecks\tloads\tcap"
    )
    .unwrap();
    let data = read(format!("{d}/{prefix}packing"));
    let mut totals = [0usize; 5];
    let mut raw_pass = 0;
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

        if !repair {
            assert_eq!(num(head.next().unwrap()), threshold);
        }
        let gamma = if repair {
            0
        } else {
            i64::from(head.next().unwrap().parse::<u32>().unwrap())
        };
        let path = head.map(|s| s.parse::<i32>().unwrap()).collect::<Path>();
        assert!(path.len() <= 24);
        let mut assigned = BTreeSet::new();
        let mut inc = vec![];
        for &v in &path {
            let j = v.unsigned_abs() as usize;
            assert!((FIRST..END).contains(&j) && assigned.insert(j));
            assert!(k == 5 || !universe.contains(&j));
            if v > 0 {
                inc.push(j);
            }
        }
        let eligible = |j: usize| k == 5 || !universe.contains(&j) || live.contains(&j);
        let mut total = k as i64 * coefficient + threshold as i64 * gamma;
        let mut weights = vec![0i64; END];
        let mut paid = [0i64; 176];
        for &j in universe {
            weights[j] = coefficient;
        }
        for j in FIRST..END {
            if zero[j] == (threshold >= 16) {
                weights[j] += gamma;
            }
        }
        // Control in doubled units. Keep ordinary rows and the mixed count
        // unchanged, but replace each rounded triple by its half-sum.
        let mut raw_total = 2 * total;
        let mut raw_weights = weights.iter().map(|t| 2 * t).collect::<Vec<_>>();
        let mut raw_paid = [0i64; 176];
        let (mut terms, mut checks, mut loads) = (0, 0, 0);
        let mut triples = 0;
        let mut occ = vec![0usize; END];
        for l in lines {
            let mut f = l.split_whitespace();
            let w = i64::from(f.next().unwrap().parse::<u32>().unwrap());
            assert!(w > 0);
            let mut touched = vec![];
            let mut np = 0;
            let mut hits = [0usize; 176];
            for field in f {
                let (row, code) = field.split_once(':').unwrap();
                let i = num(row);
                assert!((1..=rows.len()).contains(&i) && i != 277 && i != 934);
                let list = unpack(&rows[i - 1], code);
                checks += rows[i - 1].len();
                np += 1;
                for &j in &list {
                    if occ[j] == 0 {
                        touched.push(j);
                    }
                    occ[j] += 1;
                }
                for (t, &(a, b)) in pairs.iter().enumerate() {
                    hits[t] += usize::from(list.contains(&a) || list.contains(&b));
                }
            }
            assert!(np == 1 || np == 3);
            terms += 1;
            triples += usize::from(np == 3);
            assert!(terms <= 4096);
            total += w * half_up(np);
            let factor = if np == 1 { 2 * w } else { w };
            raw_total += factor * np as i64;
            loads += touched.len();
            for j in touched {
                weights[j] += w * half_up(occ[j]);
                raw_weights[j] += factor * occ[j] as i64;
                occ[j] = 0;
            }
            for (t, u) in hits.iter().enumerate() {
                paid[t] += w * half_up(*u);
                raw_paid[t] += factor * (*u as i64);
            }
        }
        let cap = (FIRST..END)
            .filter(|&j| eligible(j) && !assigned.contains(&j))
            .map(|j| weights[j])
            .max()
            .unwrap();
        assert!(cap > 0);
        let raw_cap = (FIRST..END)
            .filter(|&j| eligible(j) && !assigned.contains(&j))
            .map(|j| raw_weights[j])
            .max()
            .unwrap();
        assert!(raw_cap > 0);
        let mut hits = 0;
        for (t, &(a, b)) in pairs.iter().enumerate() {
            if repair
                && !fixed_set
                    .iter()
                    .copied()
                    .filter(|&j| j != a && j != b)
                    .map(|j| j as i32)
                    .eq(path.iter().copied())
            {
                continue;
            }
            if !eligible(a) || !eligible(b) || assigned.contains(&a) || assigned.contains(&b) {
                continue;
            }
            let fixed = weights_count(a, universe, zero, threshold, coefficient, gamma)
                + weights_count(b, universe, zero, threshold, coefficient, gamma);
            let rem = total - paid[t] - fixed - inc.iter().map(|&j| weights[j]).sum::<i64>();
            let margin = rem - (budget - inc.len()) as i64 * cap;
            if margin > 0 {
                let raw_margin = raw_total
                    - raw_paid[t]
                    - 2 * fixed
                    - inc.iter().map(|&j| raw_weights[j]).sum::<i64>()
                    - (budget - inc.len()) as i64 * raw_cap;
                hits += 1;
                proofs
                    .entry((k, t))
                    .or_default()
                    .entry(path.clone())
                    .or_insert((id, rem, margin, raw_margin));
            }
        }
        assert!(hits > 0, "empty proof {id}");
        writeln!(
            catalog,
            "{id}\t{k}\t{coefficient}\t{gamma}\t{terms}\t{triples}\t{checks}\t{loads}\t{cap}"
        )
        .unwrap();
        totals[4] += triples;
        totals[0] += 1;
        totals[1] += terms;
        totals[2] += checks;
        totals[3] += loads;
    }
    let mut log = std::fs::File::create(format!("{d}/{prefix}cases.tsv")).unwrap();
    writeln!(
        log,
        "case\tindex0\ta\tb\tpath\tproof\tremaining\tsurplus\tcontrol_surplus_x2"
    )
    .unwrap();
    let (mut impossible, mut leaves, mut gap) = (0, 0, i64::MAX);
    for k in [4, 5] {
        for (t, &(a, b)) in pairs.iter().enumerate() {
            if k == 4
                && [a, b]
                    .iter()
                    .any(|j| universe.contains(j) && !live.contains(j))
            {
                impossible += 1;
                writeln!(log, "4\t{t}\t{a}\t{b}\tinactive\t-\t-\t-\t-").unwrap();
                continue;
            }
            let paths = proofs
                .get(&(k, t))
                .unwrap_or_else(|| panic!("uncovered case {k} pair {t}"));
            let chosen = if repair {
                vec![fixed_set
                    .iter()
                    .copied()
                    .filter(|&j| j != a && j != b)
                    .map(|j| j as i32)
                    .collect::<Vec<_>>()]
            } else {
                partition(&paths.keys().map(|p| p.as_slice()).collect::<Vec<_>>())
                    .unwrap_or_else(|| panic!("incomplete case {k} pair {t}"))
            };
            for p in chosen {
                let (id, rem, margin, raw_margin) = &paths[&p];
                raw_pass += usize::from(*raw_margin > 0);
                let path = if p.is_empty() {
                    "*".to_string()
                } else {
                    p.iter().map(i32::to_string).collect::<Vec<_>>().join(",")
                };
                writeln!(
                    log,
                    "{k}\t{t}\t{a}\t{b}\t{path}\t{id}\t{rem}\t{margin}\t{raw_margin}"
                )
                .unwrap();
                leaves += 1;
                gap = gap.min(*margin);
            }
        }
    }
    let [files, terms, checks, loads, triples] = totals;
    println!("CONTROL same_weights_unrounded_positive={raw_pass} leaves={leaves}");
    println!(
        "PACKING proofs={files} terms={terms} triples={triples} checks={checks} loads={loads}"
    );
    if repair {
        println!(
            "RETAINED classes={} leaves={leaves} min_margin={gap} minimum=34",
            fixed_set.len()
        );
        return;
    }
    println!(
        "SPLIT pairs=176 cases=352 inactive={impossible} leaves={leaves} min_margin={gap} excluded={threshold} budget=28"
    );
}
#[test]
fn partitions() {
    let complete = |p: &[&[i32]]| partition(p).is_some();
    assert!(!complete(&[&[1]]));
    assert!(!complete(&[&[1], &[-2]]));
    assert!(!complete(&[&[1, 2], &[-1]]));
    assert!(complete(&[&[1, 2], &[1, -2], &[-1]]));
}
#[test]
fn rounding() {
    assert_eq!([0, 1, 2, 3].map(half_up), [0, 1, 1, 2]);
    for a in 0..=3 {
        for b in 0..=3 {
            if a + b >= 3 {
                assert!(half_up(a) + half_up(b) >= 2);
            }
        }
    }
}

//! Boundary implication at 22 zeros. The certificates here have depth at most one.
//! Check both children directly and account for unchanged cases in the ledger.
use super::{num, read, unpack, Row, END, FIRST};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
type Evidence = BTreeMap<i32, (usize, i64, i64)>;
fn choose(e: &Evidence) -> Vec<i32> {
    if e.contains_key(&0) {
        return vec![0];
    }
    let a = *e
        .keys()
        .find(|&&v| v < 0 && e.contains_key(&-v))
        .expect("missing complementary branch");
    vec![a, -a]
}
pub(super) fn check(
    d: &str,
    rows: &[Row],
    u: &BTreeSet<usize>,
    live: &BTreeSet<usize>,
    zero: &[bool],
) {
    let data = read(format!("{d}/boundary"));
    let mut evidence = vec![vec![Evidence::new(); 176]; 2];
    let mut metrics = [0usize; 5];
    let pairs = &rows[276];
    let mut marked = vec![false; END];
    for &j in u {
        assert!(!zero[j]);
        marked[j] = true;
    }
    let mut choices = vec![None; END];
    for (q, &(a, b)) in pairs.iter().enumerate() {
        choices[a] = Some(q);
        choices[b] = Some(q);
    }
    let mut file = std::fs::File::create(format!("{d}/boundary-cost.tsv")).unwrap();
    writeln!(
        file,
        "proof\tmixed\tmixed_weight\tzero_weight\tcondition\tcap\thits"
    )
    .unwrap();
    for (id, r) in data.split_terminator("\n\n").enumerate() {
        let mut it = r.lines();
        let mut h = it.next().unwrap().split_whitespace();
        let k = match h.next() {
            Some("2") => 4,
            Some("4") => 5,
            _ => panic!("unknown count case"),
        };
        let w = i64::from(h.next().unwrap().parse::<i32>().unwrap());
        assert!(k == 4 || w >= 0);
        assert_eq!(num(h.next().unwrap()), 22);
        let g = i64::from(h.next().unwrap().parse::<u32>().unwrap());
        let v = h.next().map_or(0, |s| {
            let n = s.parse::<i32>().unwrap();
            let j = n.unsigned_abs() as usize;
            assert!((FIRST..END).contains(&j) && (k == 5 || !marked[j]));
            n
        });
        assert!(h.next().is_none());
        let fixed = v.unsigned_abs() as usize;
        let eligible = |j: usize| k == 5 || !marked[j] || live.contains(&j);
        let mut charge = vec![[0i64; 2]; END + 176];
        let req = k as i64 * w + 22 * g;
        let mut demand = [req, 2 * req];
        for j in FIRST..END {
            let t = w * i64::from(marked[j]) + g * i64::from(zero[j]);
            charge[j] = [t, 2 * t];
        }
        for (q, &(a, b)) in pairs.iter().enumerate() {
            for l in 0..2 {
                charge[END + q][l] = charge[a][l] + charge[b][l];
            }
        }
        let mut occ = vec![0i64; END + 176];
        let mut used = vec![];
        let mut count = 0;
        for line in it {
            count += 1;
            assert!(count <= 4096);
            let mut fields = line.split_whitespace();
            let c = i64::from(fields.next().unwrap().parse::<u32>().unwrap());
            assert!(c > 0);
            let mut n = 0i64;
            for token in fields {
                let (i, s) = token.split_once(':').unwrap();
                let i = num(i);
                assert!((1..=rows.len()).contains(&i) && i != 277 && i != 934);
                let group = unpack(&rows[i - 1], s);
                metrics[3] += rows[i - 1].len();
                let mut blocks = BTreeSet::new();
                for j in group {
                    if let Some(q) = choices[j] {
                        blocks.insert(END + q);
                    }
                    if occ[j] == 0 {
                        used.push(j);
                    }
                    occ[j] += 1;
                }
                for j in blocks {
                    if occ[j] == 0 {
                        used.push(j);
                    }
                    occ[j] += 1;
                }
                n += 1;
            }
            assert!(n == 1 || n == 3);
            metrics[1] += 1;
            metrics[2] += usize::from(n == 3);
            let add = |a: &mut [i64; 2], t: i64| {
                a[0] += c * ((t + 1) / 2);
                a[1] += c * t * if n == 3 { 1 } else { 2 };
            };
            add(&mut demand, n);
            metrics[4] += used.len();
            for j in used.drain(..) {
                add(&mut charge[j], occ[j]);
                occ[j] = 0;
            }
        }
        let mut cap = [0i64; 2];
        for j in FIRST..END {
            if eligible(j) && j != fixed {
                for l in 0..2 {
                    cap[l] = cap[l].max(charge[j][l]);
                }
            }
        }
        let mut hits = 0;
        for (q, &(a, b)) in pairs.iter().enumerate() {
            if !eligible(a) || !eligible(b) || a == fixed || b == fixed {
                continue;
            }
            let mut surplus = [0i64; 2];
            for l in 0..2 {
                surplus[l] = demand[l]
                    - charge[END + q][l]
                    - if v > 0 {
                        charge[fixed][l] + 25 * cap[l]
                    } else {
                        26 * cap[l]
                    };
            }
            if surplus[0] > 0 {
                hits += 1;
                evidence[k - 4][q]
                    .entry(v)
                    .or_insert((id, surplus[0], surplus[1]));
            }
        }
        assert!(hits > 0);
        metrics[0] += 1;
        writeln!(file, "{id}\t{k}\t{w}\t{g}\t{v}\t{}\t{hits}", cap[0]).unwrap();
    }
    let mut ledger = std::fs::File::create(format!("{d}/boundary-cases.tsv")).unwrap();
    writeln!(
        ledger,
        "mixed\tindex0\ta\tb\tcase\tcondition\tproof\tsurplus\tcontrol_x2"
    )
    .unwrap();
    let (mut inactive, mut retained, mut excluded, mut leaves, mut raw) = (0, 0, 0, 0, 0);
    let mut gap = i64::MAX;
    for k in [4, 5] {
        for (q, &(a, b)) in pairs.iter().enumerate() {
            let key = format!("{k}\t{q}\t{a}\t{b}");
            if k == 4 && [a, b].iter().any(|j| u.contains(j) && !live.contains(j)) {
                writeln!(ledger, "{key}\tinactive\t-\t-\t-\t-").unwrap();
                inactive += 1;
            } else if k == 4 && zero[a] && zero[b] {
                writeln!(ledger, "{key}\tretained\t-\t-\t-\t-").unwrap();
                retained += 1;
            } else {
                let tab = &evidence[k - 4][q];
                for v in choose(tab) {
                    let (id, t, s) = tab[&v];
                    gap = gap.min(t);
                    raw += usize::from(s > 0);
                    leaves += 1;
                    writeln!(ledger, "{key}\texcluded\t{v}\t{id}\t{t}\t{s}").unwrap();
                }
                excluded += 1;
            }
        }
    }
    assert_eq!((inactive, retained, excluded), (46, 96, 210));
    let [records, terms, triples, checks, loads] = metrics;
    println!(
        "COST records={records} terms={terms} triples={triples} checks={checks} loads={loads}"
    );
    println!("BOUNDARY cases=352 inactive={inactive} retained={retained} excluded={excluded} leaves={leaves} min_margin={gap} unrounded_positive={raw}");
}
#[test]
#[should_panic]
fn unrelated_branches() {
    choose(&Evidence::from([(3, (1, 1, 1)), (-4, (2, 1, 1))]));
}

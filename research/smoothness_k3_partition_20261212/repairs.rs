//! Exhaust all single additions to the new candidate on the complete supports.
use super::{num, read, Row, END, FIRST};
use std::collections::BTreeSet;
use std::io::Write;
pub(super) fn check(d: &str, rows: &[Row], zero: &[bool]) -> Vec<usize> {
    let v = read(format!("{d}/candidate"))
        .split_whitespace()
        .map(num)
        .collect::<Vec<_>>();
    assert_eq!(v.len(), 33);
    let mut selected = vec![false; END];
    for &j in &v {
        assert!((FIRST..END).contains(&j) && !selected[j]);
        selected[j] = true;
    }
    assert_eq!((v[0], v[1]), rows[276][15]);
    let shared = read(format!("{d}/base/shared"))
        .split_whitespace()
        .map(num)
        .collect::<BTreeSet<_>>();
    assert_eq!(shared.len(), 17);
    let overlap = v.iter().filter(|x| shared.contains(x)).count();
    let uncovered = |r: &Row| !r.iter().any(|&(a, b)| selected[a] && selected[b]);
    let missing = rows
        .iter()
        .enumerate()
        .filter_map(|(i, r)| uncovered(r).then_some(i))
        .collect::<Vec<_>>();
    assert_eq!(missing.len(), 3);
    let mut count = vec![0; END];
    for &i in &missing {
        let mut add = BTreeSet::new();
        for &(a, b) in &rows[i] {
            if a == b || selected[b] {
                add.insert(a);
            }
            if selected[a] {
                add.insert(b);
            }
        }
        for j in add {
            assert!(!selected[j]);
            count[j] += 1;
        }
    }
    let repairs = (FIRST..END)
        .filter(|&j| count[j] == missing.len())
        .collect::<Vec<_>>();
    assert_eq!(repairs, [29151, 29155, 29301, 29313]);
    assert!(v[10..].iter().all(|&j| zero[j]));
    let mut out = std::fs::File::create(format!("{d}/repairs.tsv")).unwrap();
    writeln!(out, "index\tadded\tshared\tmin_private").unwrap();
    for (id, &j) in repairs.iter().enumerate() {
        let mut s = selected.clone();
        s[j] = true;
        let mut lost = vec![0; END];
        for row in rows {
            let mut it = row.iter().filter(|&&(a, b)| s[a] && s[b]);
            let &(a, b) = it.next().unwrap();
            for k in [a, b].into_iter().collect::<BTreeSet<_>>() {
                if it.clone().all(|&(x, y)| x == k || y == k) {
                    lost[k] += 1;
                }
            }
        }
        let private = v.iter().chain([&j]).map(|&k| lost[k]).min().unwrap();
        assert!(private > 0);
        writeln!(
            out,
            "{id}\t{j}\t{}\t{private}",
            overlap + usize::from(shared.contains(&j))
        )
        .unwrap();
    }
    println!(
        "REPAIRS misses={:?} shared={overlap} additions={} deletions={}",
        missing.iter().map(|x| x + 1).collect::<Vec<_>>(),
        repairs.len(),
        repairs.len() * 34
    );
    let core = read(format!("{d}/retained"))
        .split_whitespace()
        .map(num)
        .collect::<Vec<_>>();
    assert!(core.windows(2).all(|w| w[0] < w[1]));
    assert!(core.iter().all(|x| v[10..].contains(x)));
    core
}

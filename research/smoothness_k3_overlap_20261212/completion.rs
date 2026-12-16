//! Check exact conditional optima for six fixed subsets from the repair search.
use super::{num, read, Row, END, FIRST};
use std::collections::BTreeSet;
use std::io::Write;
pub(super) fn controls(d: &str, rows: &[Row], mixed: &BTreeSet<usize>) -> Vec<Vec<i32>> {
    let (a, b) = rows[276][15];
    let mut paths = vec![];
    let mut table = std::fs::File::create(format!("{d}/repairs.tsv")).unwrap();
    writeln!(table, "subset\tmiss_a\tmiss_b\tadded\tmin_private").unwrap();
    for (id, line) in read(format!("{d}/cores")).lines().enumerate() {
        let v = line.split_whitespace().map(num).collect::<Vec<_>>();
        assert_eq!(v.len(), 33);
        let mut active = vec![false; END];
        for &j in &v {
            assert!((FIRST..END).contains(&j) && !active[j]);
            active[j] = true;
        }
        let fixed = &v[..25];
        assert!(fixed.windows(2).all(|w| w[0] < w[1]));
        assert!(
            fixed.contains(&a) && fixed.contains(&b) && fixed.iter().all(|j| !mixed.contains(j))
        );
        let p = fixed
            .iter()
            .filter(|&&j| j != a && j != b)
            .map(|&j| j as i32)
            .collect::<Vec<_>>();
        assert!(p.len() == 23 && !paths.contains(&p));
        paths.push(p);
        let missing = rows
            .iter()
            .enumerate()
            .filter_map(|(i, row)| (!row.iter().any(|&(x, y)| active[x] && active[y])).then_some(i))
            .collect::<Vec<_>>();
        assert_eq!(missing.len(), 2);
        // Try every single addition that can complete the first missed row.
        let mut options = BTreeSet::new();
        for &(x, y) in &rows[missing[0]] {
            if x == y || active[y] {
                options.insert(x);
            }
            if active[x] {
                options.insert(y);
            }
        }
        let j = options
            .into_iter()
            .find(|&u| {
                rows[missing[1]]
                    .iter()
                    .any(|&(x, y)| (active[x] || x == u) && (active[y] || y == u))
            })
            .unwrap();
        assert!(!active[j]);
        active[j] = true;
        let mut private = vec![0; END];
        for row in rows {
            let mut it = row.iter().copied().filter(|&(x, y)| active[x] && active[y]);
            let (x, y) = it.next().expect("uncovered orbit");
            let mut need_x = true;
            let mut need_y = x != y;
            for (s, t) in it {
                need_x &= x == s || x == t;
                need_y &= y == s || y == t;
            }
            private[x] += need_x as usize;
            private[y] += need_y as usize;
        }
        let min = v.iter().chain([&j]).map(|&u| private[u]).min().unwrap();
        assert!(min > 0);
        writeln!(
            table,
            "{id}\t{}\t{}\t{j}\t{min}",
            missing[0] + 1,
            missing[1] + 1
        )
        .unwrap();
    }
    assert_eq!(paths.len(), 6);
    paths
}

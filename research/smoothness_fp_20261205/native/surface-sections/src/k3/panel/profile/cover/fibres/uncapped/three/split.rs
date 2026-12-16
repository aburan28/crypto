use super::*;

pub(super) struct Solution {
    pub cap: i32,
    pub tie: usize,
    pub word: [i32; 3],
}
pub(super) fn pack(x: &Label) -> i64 {
    assert!(x.iter().all(|v| v.abs() <= 30));
    x.iter().fold(0, |z, &u| 64 * z + i64::from(u))
}
pub(super) fn solve(
    id: usize,
    letters: &[Letter],
    groups: &[(u64, Vec<Item>)],
    out: &str,
) -> (Vec<Solution>, i32) {
    let items = groups
        .iter()
        .flat_map(|(s, r)| r.iter().map(|item| (*s, item)))
        .collect::<Vec<_>>();
    let mut found = items.iter().map(|_| None).collect::<Vec<_>>();
    let keys = letters.iter().map(|x| pack(&x.v)).collect::<Vec<_>>();
    let mut reached = 0;
    let mut threshold = 0;
    let mut costs = String::from(
        "cap\tadded\tsigned_padded\tfour_miss\tfive_miss\tpair_trials\tkeys\tprobes\n",
    );
    let old = letters.partition_point(|x| x.cap == 0);
    for cap in [0, 4, 6, 8, 10, 12, 14, 16, 32] {
        let n = letters.partition_point(|x| x.cap <= cap);
        let mut b = HashMap::new();
        let mut trials = 0;
        let mut probes = 0;
        if reached < items.len() && cap > 4 {
            for i in 0..n {
                for j in 0..=i {
                    trials += 1;
                    b.entry(keys[i] + keys[j])
                        .or_insert([letters[i].id, letters[j].id]);
                }
            }
            for ((_, item), slot) in items.iter().zip(&mut found) {
                if slot.is_some() {
                    continue;
                }
                'ties: for (tie, v) in item.ties.iter().enumerate() {
                    let target = pack(v);
                    for i in 0..n {
                        probes += 1;
                        if let Some(&[x, y]) = b.get(&(target - keys[i])) {
                            *slot = Some(Solution {
                                cap,
                                tie,
                                word: [letters[i].id, x, y],
                            });
                            reached += 1;
                            threshold = cap;
                            break 'ties;
                        }
                    }
                }
            }
        }
        let mut fail = [0; 2];
        for ((_, t), ans) in items.iter().zip(&found) {
            if ans.is_none() {
                fail[t.best.word.len() - 4] += weight(t.q)
            }
        }
        writeln!(
            costs,
            "{cap}\t{}\t{n}\t{}\t{}\t{trials}\t{}\t{probes}",
            (n - old) / 2,
            fail[0],
            fail[1],
            b.len()
        )
        .unwrap();
    }
    println!(
        "THREE id={id} groups={} orbits={} cap={threshold}\n{costs}",
        groups.len(),
        items.len()
    );
    assert_eq!(reached, items.len());
    std::fs::write(format!("{out}/counts-{id}.tsv"), costs).unwrap();
    (found.into_iter().map(Option::unwrap).collect(), threshold)
}

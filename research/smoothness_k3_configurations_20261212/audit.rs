//! Check serialized assignments directly on support rows, using thirtieths.
//! No dependence on the constructor's chosen masks, padding, or edge list.
use std::collections::BTreeSet;
use std::fs::read_to_string as read;
const END: usize = 31792;
fn n(s: &str) -> usize {
    s.parse().unwrap()
}
fn parse(s: &str) -> Vec<usize> {
    let mut v = vec![0usize; END];
    for p in s.split(',') {
        let (id, a) = p.split_once(':').unwrap();
        let (j, w) = (n(id), n(a));
        assert!((15504..END).contains(&j) && (1..=30).contains(&w));
        assert_eq!(v[j], 0);
        v[j] = w;
    }
    v
}
fn main() {
    let mut zero = vec![false; END];
    for l in read("top/pool-4.tsv").unwrap().lines().skip(1) {
        let (id, x) = l.split_once('\t').unwrap();
        zero[n(id)] = x.split(',').nth(8).unwrap() == "0";
    }
    let mut rows = vec![];
    let mut choices = vec![];
    for line in read("top/support-4.tsv").unwrap().lines().skip(1) {
        let mut fields = line.split('\t');
        let i = n(fields.next().unwrap());
        let r = fields
            .nth(1)
            .unwrap()
            .split(';')
            .map(|s| match s.split_once(',') {
                Some((a, b)) => (n(a), n(b)),
                None => (n(s), n(s)),
            })
            .collect::<Vec<_>>();
        if i == 277 {
            choices = r.clone();
        }
        if r.iter().all(|&(x, y)| x != y || !zero[x]) {
            rows.push(r);
        }
    }
    assert_eq!((rows.len(), choices.len()), (52, 176));
    let mut half = vec![2; END];
    let mut active = vec![false; END];
    let mut cuts = vec![[false; 3]; END];
    let mut slots = vec![];
    for l in read("membership.tsv").unwrap().lines().skip(1) {
        let p = l.split('\t').map(n).collect::<Vec<_>>();
        let j = p[1];
        assert!(half[j] == 2 && p[0] <= 1);
        half[j] = p[0];
        active[j] = p[3] == 1;
        cuts[j] = [p[4] == 1, p[5] == 1, active[j]];
        slots.push(j);
    }
    assert_eq!(slots.len(), 796);
    let mut seen = BTreeSet::new();
    let mut triples = 0u64;
    for z in 18..=21 {
        for l in read(format!("z{z}.tsv")).unwrap().lines().skip(1) {
            let p = l.split('\t').collect::<Vec<_>>();
            assert_eq!(p.len(), 10);
            let (q, m, h) = (n(p[0]), n(p[1]), n(p[3]));
            let c = match p[4] {
                "cover16" => 0,
                "cover12" => 1,
                "active" => 2,
                _ => panic!(),
            };
            assert!(seen.insert((z, q, m, c)) && n(p[2]) == z && h <= 1);
            let (a, b) = choices[q];
            let weights = parse(p[8]);
            let integer = parse(p[9]);
            for w in [&weights, &integer] {
                assert_eq!((w[a], w[b]), (30, 30));
                assert_eq!(w.iter().sum::<usize>(), 840);
                assert_eq!(
                    w.iter()
                        .zip(&zero)
                        .filter(|(_, g)| **g)
                        .map(|(x, _)| x)
                        .sum::<usize>(),
                    30 * z
                );
                assert_eq!(slots.iter().map(|&j| w[j]).sum::<usize>(), 30 * m);
                if m == 4 {
                    assert!(slots.iter().all(|&j| w[j] == 0 || active[j]));
                }
            }
            assert!(integer.iter().all(|&w| w == 0 || w == 30));
            assert!(rows
                .iter()
                .all(|r| r.iter().any(|&(x, y)| integer[x] == 30 && integer[y] == 30)));
            let lhs = |v: &[usize]| {
                slots
                    .iter()
                    .filter(|&&j| half[j] == h)
                    .map(|&j| v[j] * (1 + usize::from(cuts[j][c])))
                    .sum::<usize>()
            };
            let rhs = if c == 2 { 120 } else { 90 };
            assert_eq!((lhs(&weights), rhs), (n(p[6]), n(p[7])));
            assert!(lhs(&weights) < rhs && lhs(&integer) >= rhs);
            // Bit zero represents any integral hit. Merging such tokens
            // is conservative by subadditivity of the rounded coefficient.
            let mut bit = vec![0usize; END];
            let mut cost = vec![0, 30];
            for (j, &w) in weights.iter().enumerate() {
                if w == 0 || w == 30 {
                    continue;
                }
                assert!(cost.len() < 1024);
                bit[j] = cost.len();
                for k in 0..cost.len() {
                    cost.push(cost[k] + w);
                }
            }
            let masks = rows
                .iter()
                .map(|r| {
                    let mut mask = 0;
                    for &(x, y) in r {
                        if weights[x] == 30 && weights[y] == 30 {
                            return 1usize;
                        }
                        if x == y {
                            mask |= bit[x];
                        }
                    }
                    assert!(cost[mask] >= 30, "insufficient singletons");
                    mask
                })
                .collect::<Vec<_>>();
            let mut low = usize::MAX;
            for (i, &x) in masks.iter().enumerate() {
                for (j, &y) in masks[..=i].iter().enumerate() {
                    for &v in &masks[..=j] {
                        // A charge of one for the union, one more for three hits.
                        low = low.min(cost[x | y | v] + cost[x & y & v]);
                        triples += 1;
                    }
                }
            }
            assert_eq!(low, n(p[5]));
            assert!(low >= 60);
        }
    }
    let mut expected = BTreeSet::new();
    for (q, &(a, b)) in choices.iter().enumerate() {
        for z in 18..=21 {
            let touched = |j: usize| half[j] < 2;
            for c in [0, 1] {
                expected.insert((z, q, 5, c));
                if [a, b].iter().all(|&j| !touched(j) || active[j]) {
                    expected.insert((z, q, 4, c));
                }
            }
            if !touched(a) && !touched(b) {
                expected.insert((z, q, 5, 2));
            }
        }
    }
    assert!(seen == expected, "incomplete or extra assignment");
    assert_eq!((seen.len(), triples), (2960, 2960 * 52 * 53 * 54 / 6));
    println!(
        "AUDIT assignments={} triples={triples} missing=0",
        seen.len()
    );
}

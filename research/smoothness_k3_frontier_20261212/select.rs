//! Select a union of complete signed subtrees from discovery output.
//! This is a packing aid. The independent partition checker recomputes
//! every coefficient and branch after selection.
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
type Path = Vec<i32>;
type Plans = BTreeMap<Path, usize>;
const FIRST: usize = 15504;
const END: usize = 31792;
const PAIRS: usize = 176;
fn num(s: &str) -> usize {
    s.parse().unwrap()
}
fn read(s: &str) -> String {
    std::fs::read_to_string(s).unwrap()
}

// One variable must have a complete continuation on each side.
// Prefer the smallest set of additional records for this choice of F.
fn select(available: &Plans, prefix: &mut Path, used: &BTreeSet<usize>) -> Option<BTreeSet<usize>> {
    if let Some(&id) = available.get(prefix) {
        return Some(BTreeSet::from([id]));
    }
    let vars = available
        .keys()
        .filter(|p| p.starts_with(prefix))
        .map(|p| p[prefix.len()].abs())
        .collect::<BTreeSet<_>>();
    let mut best = None;
    for j in vars {
        let mut both = BTreeSet::new();
        let mut complete = true;
        for v in [-j, j] {
            prefix.push(v);
            let next = select(available, prefix, used);
            prefix.pop();
            if let Some(ids) = next {
                both.extend(ids);
            } else {
                complete = false;
                break;
            }
        }
        if complete {
            let candidate = (both.difference(used).count(), both.len(), both);
            if best.as_ref().is_none_or(|current| candidate < *current) {
                best = Some(candidate);
            }
        }
    }
    best.map(|(_, _, ids)| ids)
}
fn main() {
    let args = std::env::args().collect::<Vec<_>>();
    let t = num(&args[1]);
    assert!(matches!(t, 11 | 12 | 22 | 23));
    let mut plans = vec![vec![Plans::new(); PAIRS]; 2];
    let mut g = vec![0; END];
    for l in read("top/pool-4.tsv").lines().skip(1) {
        let (j, label) = l.split_once('\t').unwrap();
        g[num(j)] = label
            .split(',')
            .nth(8)
            .unwrap()
            .parse::<i32>()
            .unwrap()
            .unsigned_abs() as usize;
    }
    let mut mixed = BTreeSet::new();
    let rows = read("top/support-4.tsv")
        .lines()
        .skip(1)
        .map(|l| {
            let r = l
                .split('\t')
                .nth(2)
                .unwrap()
                .split(';')
                .map(|p| match p.split_once(',') {
                    Some((a, b)) => [num(a), num(b)],
                    None => [num(p); 2],
                })
                .collect::<Vec<_>>();
            let kinds = r
                .iter()
                .filter(|[a, b]| a == b)
                .fold(0, |m, &[j, _]| m | 1 << g[j]);
            if kinds == 6 {
                mixed.extend(r.iter().flatten().copied());
            }
            r
        })
        .collect::<Vec<_>>();
    let active = read("active-mixed")
        .split_whitespace()
        .map(num)
        .collect::<BTreeSet<_>>();
    assert_eq!((rows.len(), mixed.len(), active.len()), (2137, 796, 124));
    let pairs = &rows[276];
    assert_eq!(pairs.len(), PAIRS);
    let mut forced = vec![0; END];
    for (q, &[a, b]) in pairs.iter().enumerate() {
        forced[a] = END + q;
        forced[b] = END + q;
    }
    let mut limited = vec![false; END];
    for &j in mixed.difference(&active) {
        limited[j] = true;
    }
    let data = read(&args[2]);
    let records = data.split_terminator("\n\n").collect::<Vec<_>>();
    let mut occ = vec![0u8; END + PAIRS];
    let mut stamp = vec![0; END + PAIRS];
    let mut tick = 0u64;
    let mut touched = vec![];
    for (id, record) in records.iter().enumerate() {
        let mut lines = record.lines();
        let mut h = lines.next().unwrap().split_whitespace();
        let k = match h.next().unwrap() {
            "2" => 4,
            "4" => 5,
            _ => panic!("bad case"),
        };
        let c = i64::from(h.next().unwrap().parse::<i32>().unwrap());
        assert!(k == 4 || c >= 0);
        assert_eq!(num(h.next().unwrap()), t);
        let gamma = i64::from(h.next().unwrap().parse::<u32>().unwrap());
        let path = h.map(|v| v.parse::<i32>().unwrap()).collect::<Path>();
        assert!(path.len() <= 24);
        let mut fixed = vec![false; END];
        let mut included = vec![];
        for &v in &path {
            let j = v.unsigned_abs() as usize;
            assert!((FIRST..END).contains(&j) && !fixed[j]);
            assert!(k == 5 || !mixed.contains(&j));
            fixed[j] = true;
            if v > 0 {
                included.push(j);
            }
        }
        let mut charge = vec![0i64; END + PAIRS];
        let mut value = k as i64 * c + t as i64 * gamma;
        for j in FIRST..END {
            charge[j] =
                c * i64::from(mixed.contains(&j)) + gamma * i64::from((g[j] == 0) == (t >= 16));
            if forced[j] != 0 {
                charge[forced[j]] += charge[j];
            }
        }
        for (r, line) in lines.enumerate() {
            assert!(r < 4096);
            let mut it = line.split_whitespace();
            let w = i64::from(it.next().unwrap().parse::<u32>().unwrap());
            let mut n = 0;
            for field in it {
                tick += 1;
                n += 1;
                assert!(n <= 3);
                let (i, code) = field.split_once(':').unwrap();
                let i = num(i);
                assert!((1..=2137).contains(&i) && i != 277 && i != 934);
                let mut bits = code.chars().flat_map(|c| {
                    let v = c.to_digit(16).unwrap();
                    (0..4).map(move |k| (v >> k) & 1)
                });
                for &[a, b] in &rows[i - 1] {
                    let j = if a == b || bits.next().unwrap() == 0 {
                        a
                    } else {
                        b
                    };
                    // Each projected row charges a slot or the chosen F at most once.
                    for v in [j, forced[j]] {
                        if v == 0 || stamp[v] == tick {
                            continue;
                        }
                        stamp[v] = tick;
                        if occ[v] == 0 {
                            touched.push(v);
                        }
                        occ[v] += 1;
                    }
                }
                let pad = bits.collect::<Vec<_>>();
                assert!(pad.len() < 4 && pad.iter().all(|&b| b == 0));
            }
            assert!(w > 0 && (n == 1 || n == 3));
            value += w * ((n + 1) / 2);
            for j in touched.drain(..) {
                charge[j] += w * ((i64::from(occ[j]) + 1) / 2);
                occ[j] = 0;
            }
        }
        let cap = (FIRST..END)
            .filter(|&j| !fixed[j] && (k == 5 || !limited[j]))
            .map(|j| charge[j])
            .max()
            .unwrap();
        assert!(cap > 0);
        let residual = value
            - included.iter().map(|&j| charge[j]).sum::<i64>()
            - cap * (26 - included.len()) as i64;
        for (q, &[a, b]) in pairs.iter().enumerate() {
            if fixed[a] || fixed[b] || k == 4 && (limited[a] || limited[b]) {
                continue;
            }
            if residual > charge[END + q] {
                plans[k - 4][q].entry(path.clone()).or_insert(id);
            }
        }
    }
    let mut used = BTreeSet::new();
    let mut missing = vec![];
    let mut leaves = 0;
    let mut inactive = 0;
    for k in [4, 5] {
        for (q, &[a, b]) in pairs.iter().enumerate() {
            if k == 4 && (limited[a] || limited[b]) {
                inactive += 1;
                continue;
            }
            if let Some(ids) = select(&plans[k - 4][q], &mut vec![], &used) {
                leaves += ids.len();
                used.extend(ids);
            } else {
                missing.push((k, q));
            }
        }
    }
    println!(
        "SELECT threshold={t} input={} inactive={inactive} selected={} leaves={leaves} missing={}",
        records.len(),
        used.len(),
        missing.len()
    );
    assert_eq!(inactive, 46);
    assert!(missing.is_empty(), "missing partitions {missing:?}");
    // Never publish a partial selection or overwrite an existing result.
    let mut output = std::fs::File::create_new(&args[3]).unwrap();
    for id in used {
        writeln!(output, "{}\n", records[id]).unwrap();
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn missing_branch() {
        let mut p = Plans::from([(vec![-3], 0), (vec![3, 4], 1), (vec![-4], 2)]);
        assert!(select(&p, &mut vec![], &BTreeSet::new()).is_none());
        p.insert(vec![3, -4], 3);
        assert_eq!(
            select(&p, &mut vec![], &BTreeSet::new()),
            Some(BTreeSet::from([0, 1, 3]))
        );
    }
    #[test]
    fn reuse() {
        let p = Plans::from([(vec![3], 0), (vec![-3], 1), (vec![4], 2), (vec![-4], 3)]);
        assert_eq!(
            select(&p, &mut vec![], &BTreeSet::from([2, 3])),
            Some(BTreeSet::from([2, 3]))
        );
    }
}

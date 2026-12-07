//! Independent native audit of census.rs's TSV. It builds the base by a
//! full x-scan, uses Euclidean inverses and affine group addition, and
//! exhausts signed six-tuples. This O(p)+O(B^6) work is validation only.
//! Build: rustc --edition=2021 -O -D warnings verify.rs -o verify
//! Run: verify audit raw.tsv | verify mutate raw.tsv mutated.tsv

use std::collections::{BTreeMap, HashMap, HashSet};
use std::env;
use std::fs;

const P: u64 = 131071;
const N: u64 = 131017;
type Witness = ([u8; 6], u8);

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
struct Point {
    x: u64,
    y: u64,
}
fn add(a: u64, b: u64) -> u64 {
    (a + b) % P
}
fn sub(a: u64, b: u64) -> u64 {
    (a + P - b) % P
}
fn mul(a: u64, b: u64) -> u64 {
    (a * b) % P
}
fn power(mut a: u64, mut e: u64) -> u64 {
    let mut z = 1;
    while e > 0 {
        if e % 2 == 1 {
            z = mul(z, a)
        }
        a = mul(a, a);
        e /= 2;
    }
    z
}
fn inverse(a: u64) -> u64 {
    assert_ne!(a, 0);
    let (mut r, mut new_r) = (P as i64, a as i64);
    let (mut t, mut new_t) = (0i64, 1i64);
    while new_r != 0 {
        let quotient = r / new_r;
        (r, new_r) = (new_r, r - quotient * new_r);
        (t, new_t) = (new_t, t - quotient * new_t);
    }
    assert_eq!(r, 1);
    t.rem_euclid(P as i64) as u64
}
fn rhs(x: u64) -> u64 {
    add(sub(mul(mul(x, x), x), mul(3, x)), 40)
}
fn on(q: Point) -> bool {
    q.x < P && q.y < P && mul(q.y, q.y) == rhs(q.x)
}
fn neg(q: Point) -> Point {
    Point {
        x: q.x,
        y: sub(0, q.y),
    }
}
fn group(a: Option<Point>, b: Option<Point>) -> Option<Point> {
    let (Some(a), Some(b)) = (a, b) else {
        return a.or(b);
    };
    if a.x == b.x && add(a.y, b.y) == 0 {
        return None;
    }
    let slope = if a.x == b.x {
        mul(sub(mul(3, mul(a.x, a.x)), 3), inverse(mul(2, a.y)))
    } else {
        mul(sub(b.y, a.y), inverse(sub(b.x, a.x)))
    };
    let x = sub(sub(mul(slope, slope), a.x), b.x);
    let y = sub(mul(slope, sub(a.x, x)), a.y);
    let out = Point { x, y };
    assert!(on(out));
    Some(out)
}
fn scalar(q: Point, mut k: u64) -> Option<Point> {
    let mut acc = None;
    let mut step = Some(q);
    while k > 0 {
        if k % 2 == 1 {
            acc = group(acc, step)
        }
        k /= 2;
        if k != 0 {
            step = group(step, step)
        }
    }
    acc
}
fn dickson(mut x: u64, b: u64) -> u64 {
    for _ in 0..b.trailing_zeros() {
        x = sub(mul(x, x), 2)
    }
    x
}
fn base(b: u64) -> Vec<Point> {
    let mut roots = 0;
    let mut out = Vec::new();
    for x in 0..P {
        if dickson(x, b) != 0 {
            continue;
        }
        roots += 1;
        let f = rhs(x);
        let y = power(f, (P + 1) / 4);
        if mul(y, y) == f {
            assert_ne!(y, 0);
            out.push(Point { x, y: y.min(P - y) })
        }
    }
    assert_eq!(roots, b);
    assert_eq!(out.len(), if b == 16 { 8 } else { 11 });
    out
}
fn signed(base: &[Point], idx: u8, negative: bool) -> Point {
    let q = base[idx as usize];
    if negative {
        neg(q)
    } else {
        q
    }
}
fn unpack(s: &str) -> Witness {
    let (ids, mask) = s.split_once(':').expect("witness separator");
    let items: Vec<u8> = ids
        .split(',')
        .map(|x| x.parse::<u8>().expect("witness index"))
        .collect();
    assert_eq!(items.len(), 6);
    let idx: [u8; 6] = items.try_into().unwrap();
    for j in 1..6 {
        assert!(
            idx[j - 1] < idx[j],
            "witness columns are not distinct/sorted"
        )
    }
    let mask = mask.parse::<u8>().expect("witness mask");
    assert!(mask < 64);
    (idx, mask)
}
fn witness_sum(base: &[Point], (idx, mask): Witness) -> Option<Point> {
    let mut sum = None;
    for j in 0..6 {
        assert!((idx[j] as usize) < base.len());
        sum = group(sum, Some(signed(base, idx[j], mask & (1 << j) != 0)));
    }
    sum
}
fn truth(base: &[Point]) -> HashMap<Option<Point>, Vec<Witness>> {
    let mut out: HashMap<Option<Point>, Vec<Witness>> = HashMap::new();
    let l = base.len();
    for a in 0..l {
        for b in a + 1..l {
            for c in b + 1..l {
                for d in c + 1..l {
                    for e in d + 1..l {
                        for g in e + 1..l {
                            let idx = [a as u8, b as u8, c as u8, d as u8, e as u8, g as u8];
                            for mask in 0..64u8 {
                                let pair = (idx, mask);
                                out.entry(witness_sum(base, pair)).or_default().push(pair);
                            }
                        }
                    }
                }
            }
        }
    }
    out
}
fn rank(rows: &[(Witness, u64)], l: usize, q: u64) -> usize {
    let mut a = Vec::<Vec<u64>>::new();
    for &((idx, mask), _) in rows {
        let mut row = vec![0; l];
        for j in 0..6 {
            row[idx[j] as usize] = if mask & (1 << j) != 0 { q - 1 } else { 1 };
        }
        a.push(row)
    }
    let mut r = 0;
    for c in 0..l {
        if r == a.len() {
            break;
        }
        let Some(pivot) = (r..a.len()).find(|&j| a[j][c] != 0) else {
            continue;
        };
        a.swap(r, pivot);
        let inv = mod_pow(a[r][c], q - 2, q);
        for j in c..l {
            a[r][j] = a[r][j] * inv % q
        }
        for i in 0..a.len() {
            if i != r {
                let factor = a[i][c];
                for j in c..l {
                    a[i][j] = (a[i][j] + q - factor * a[r][j] % q) % q
                }
            }
        }
        r += 1;
    }
    r
}
fn mod_pow(mut a: u64, mut e: u64, q: u64) -> u64 {
    let mut v = 1;
    while e > 0 {
        if e & 1 == 1 {
            v = v * a % q
        }
        a = a * a % q;
        e >>= 1;
    }
    v
}
fn fields(line: &str) -> (&str, BTreeMap<&str, &str>) {
    let mut parts = line.split('\t');
    let kind = parts.next().expect("empty line");
    let mut map = BTreeMap::new();
    for item in parts {
        let (key, value) = item.split_once('=').expect("key=value");
        assert!(map.insert(key, value).is_none(), "duplicate field {key}");
    }
    (kind, map)
}
fn only(map: &BTreeMap<&str, &str>, names: &[&str]) {
    assert_eq!(map.keys().copied().collect::<Vec<_>>(), {
        let mut expected = names.to_vec();
        expected.sort_unstable();
        expected
    });
}
fn number(map: &BTreeMap<&str, &str>, name: &str) -> u64 {
    map.get(name)
        .unwrap_or_else(|| panic!("missing {name}"))
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid {name}"))
}
fn validate(raw: &str) {
    let g = Point { x: 0, y: 81538 };
    assert!(on(g));
    assert_eq!(scalar(g, N), None);
    for factor in [37, 3541] {
        assert_ne!(scalar(g, N / factor), None)
    }
    let mut log_table = HashMap::new();
    let mut walk = None;
    for d in 0..N {
        if let Some(p) = walk {
            assert!(log_table.insert(p, d).is_none(), "G not full order")
        }
        walk = group(walk, Some(g));
    }
    assert_eq!(walk, None);
    assert_eq!(log_table.len() as u64, N - 1);
    let mut bases = HashMap::new();
    let mut truths = HashMap::new();
    for b in [16, 32] {
        let points = base(b);
        let truth_map = truth(&points);
        bases.insert(b, points);
        truths.insert(b, truth_map);
    }
    let summary_fields = [
        "B",
        "L",
        "M",
        "total",
        "support",
        "queries",
        "direct_base",
        "hit_queries",
        "rows",
        "candidates",
        "rank37",
        "rank3541",
        "descent_queries",
        "descent_shift",
        "setup_mul",
        "table_mul",
        "direct_mul",
        "search_mul",
        "solve_mul",
        "descent_mul",
        "table_inv",
        "direct_inv",
        "search_inv",
        "solve_inv",
        "descent_inv",
        "elapsed_ms",
    ];
    let mut seen = HashSet::new();
    let mut observed: HashMap<(u64, u64), Vec<Witness>> = HashMap::new();
    let mut reported: HashMap<(u64, u64), (u64, String)> = HashMap::new();
    let mut summaries = HashMap::new();
    let mut descents = HashMap::new();
    for line in raw.lines() {
        assert!(!line.is_empty());
        let (kind, map) = fields(line);
        match kind {
            "row" => {
                only(
                    &map,
                    &[
                        "B",
                        "k",
                        "x",
                        "y",
                        "L",
                        "M",
                        "candidates",
                        "count",
                        "first",
                        "mul",
                        "inv",
                        "group",
                    ],
                );
                let b = number(&map, "B");
                let k = number(&map, "k");
                assert!([16, 32].contains(&b) && (1..=128).contains(&k));
                assert!(seen.insert((b, k)));
                let points = &bases[&b];
                let target = scalar(g, k).unwrap();
                assert_eq!((number(&map, "x"), number(&map, "y")), (target.x, target.y));
                assert!(!points.iter().any(|q| q.x == target.x));
                assert_eq!(number(&map, "L"), points.len() as u64);
                assert_eq!(number(&map, "M"), 8 * choose3(points.len()));
                let expected = truths[&b].get(&Some(target)).map_or(0, |v| v.len() as u64);
                assert_eq!(number(&map, "count"), expected);
                let first = map["first"];
                if expected == 0 {
                    assert_eq!(first, "-")
                } else {
                    let witness = unpack(first);
                    assert_eq!(witness, truths[&b][&Some(target)][0]);
                    assert_eq!(witness_sum(points, witness), Some(target));
                }
                for name in ["candidates", "mul", "inv", "group"] {
                    let _ = number(&map, name);
                }
                reported.insert((b, k), (expected, first.to_owned()));
            }
            "direct_base" => {
                only(&map, &["B", "k", "x", "y", "column"]);
                let b = number(&map, "B");
                let k = number(&map, "k");
                assert!([16, 32].contains(&b) && (1..=128).contains(&k));
                assert!(seen.insert((b, k)));
                let target = scalar(g, k).unwrap();
                assert_eq!((number(&map, "x"), number(&map, "y")), (target.x, target.y));
                let j = number(&map, "column") as usize;
                assert_eq!(bases[&b][j].x, target.x);
            }
            "relation" => {
                only(&map, &["B", "k", "witness"]);
                let b = number(&map, "B");
                let k = number(&map, "k");
                assert!([16, 32].contains(&b) && (1..=128).contains(&k));
                let witness = unpack(map["witness"]);
                assert_eq!(witness_sum(&bases[&b], witness), scalar(g, k));
                observed.entry((b, k)).or_default().push(witness);
            }
            "summary" => {
                only(&map, &summary_fields);
                let b = number(&map, "B");
                assert!([16, 32].contains(&b));
                assert!(summaries.insert(b, map).is_none());
            }
            "descent" => {
                only(
                    &map,
                    &["B", "t", "x", "y", "column", "witness", "recovered"],
                );
                let b = number(&map, "B");
                assert!([16, 32].contains(&b));
                assert!(descents.insert(b, map).is_none());
            }
            _ => panic!("unexpected TSV kind {kind}"),
        }
    }
    assert_eq!(seen.len(), 256);
    assert_eq!(summaries.len(), 2);
    for b in [16, 32] {
        let points = &bases[&b];
        let truth_map = &truths[&b];
        let mut equations = Vec::new();
        let mut queries = 0;
        let mut base_direct = 0;
        let mut hits = 0;
        for k in 1..=128 {
            let target = scalar(g, k).unwrap();
            if points.iter().any(|q| q.x == target.x) {
                base_direct += 1;
                continue;
            }
            queries += 1;
            let expected = truth_map.get(&Some(target)).cloned().unwrap_or_default();
            let got = observed.remove(&(b, k)).unwrap_or_default();
            let mut got_sorted = got.clone();
            got_sorted.sort_unstable();
            assert_eq!(got_sorted, expected, "relation set B={b} k={k}");
            assert_eq!(reported[&(b, k)].0, expected.len() as u64);
            if !got.is_empty() {
                hits += 1
            }
            for row in got {
                equations.push((row, k))
            }
        }
        let summary = &summaries[&b];
        assert_eq!(number(summary, "L"), points.len() as u64);
        assert_eq!(number(summary, "M"), 8 * choose3(points.len()));
        assert_eq!(number(summary, "total"), 64 * choose6(points.len()));
        assert_eq!(number(summary, "support"), truth_map.len() as u64);
        assert_eq!(number(summary, "queries"), queries);
        assert_eq!(number(summary, "direct_base"), base_direct);
        assert_eq!(number(summary, "hit_queries"), hits);
        assert_eq!(number(summary, "rows"), equations.len() as u64);
        assert_eq!(
            number(summary, "rank37"),
            rank(&equations, points.len(), 37) as u64
        );
        assert_eq!(
            number(summary, "rank3541"),
            rank(&equations, points.len(), 3541) as u64
        );
        for &((idx, mask), k) in &equations {
            let mut lhs = 0;
            for j in 0..6 {
                let log = log_table[&points[idx[j] as usize]];
                lhs = if mask & (1 << j) != 0 {
                    (lhs + N - log) % N
                } else {
                    (lhs + log) % N
                };
            }
            assert_eq!(lhs, k);
        }
        for name in [
            "candidates",
            "descent_queries",
            "setup_mul",
            "table_mul",
            "direct_mul",
            "search_mul",
            "solve_mul",
            "descent_mul",
            "table_inv",
            "direct_inv",
            "search_inv",
            "solve_inv",
            "descent_inv",
            "elapsed_ms",
        ] {
            let _ = number(summary, name);
        }
        let shift = summary["descent_shift"];
        if let Some(d) = descents.get(&b) {
            let t = number(d, "t");
            assert_eq!(shift, format!("Some({t})"));
            assert_eq!(number(d, "recovered"), 257);
            let target = scalar(g, 257 + t).unwrap();
            assert_eq!((number(d, "x"), number(d, "y")), (target.x, target.y));
            if d["column"] == "-" {
                let witness = unpack(d["witness"]);
                assert_eq!(witness_sum(points, witness), Some(target));
                let mut total = 0;
                for j in 0..6 {
                    let log = log_table[&points[witness.0[j] as usize]];
                    total = if witness.1 & (1 << j) != 0 {
                        (total + N - log) % N
                    } else {
                        (total + log) % N
                    };
                }
                assert_eq!((total + N - t) % N, 257);
            } else {
                assert_eq!(d["witness"], "-");
                let j = d["column"].parse::<usize>().unwrap();
                assert_eq!(points[j].x, target.x);
                assert_eq!((log_table[&target] + N - t) % N, 257);
            }
        } else {
            assert_eq!(shift, "None")
        }
        println!(
            "VERIFIED B={b} L={} queries={queries} rows={} rank37={} rank3541={} descent={shift}",
            points.len(),
            equations.len(),
            rank(&equations, points.len(), 37),
            rank(&equations, points.len(), 3541)
        );
    }
    assert!(observed.is_empty());
}
fn choose3(l: usize) -> u64 {
    (l * (l - 1) * (l - 2) / 6) as u64
}
fn choose6(l: usize) -> u64 {
    ((l - 5..=l).product::<usize>() / 720) as u64
}
fn mutate(raw: &str) -> String {
    let mut lines = Vec::new();
    let mut changed = false;
    for line in raw.lines() {
        if !changed && line.starts_with("row\t") {
            let (kind, map) = fields(line);
            assert_eq!(kind, "row");
            let old = number(&map, "x");
            let mut parts = Vec::new();
            for item in line.split('\t') {
                if let Some(value) = item.strip_prefix("x=") {
                    assert_eq!(value.parse::<u64>().unwrap(), old);
                    parts.push(format!("x={}", (old + 1) % P));
                } else {
                    parts.push(item.to_string())
                }
            }
            lines.push(parts.join("\t"));
            changed = true;
        } else {
            lines.push(line.to_owned())
        }
    }
    assert!(changed);
    lines.join("\n") + "\n"
}
fn main() {
    let args: Vec<String> = env::args().collect();
    match args.as_slice() {
        [_, mode, path] if mode == "audit" => {
            let raw = fs::read_to_string(path).expect("raw TSV");
            validate(&raw);
        }
        [_, mode, input, output] if mode == "mutate" => {
            let raw = fs::read_to_string(input).expect("raw TSV");
            fs::write(output, mutate(&raw)).expect("mutated TSV");
        }
        _ => panic!("usage: verify audit RAW.tsv | verify mutate RAW.tsv MUTATED.tsv"),
    }
}
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn raw_mutation_changes_only_target_x() {
        let before = "row\tB=16\tk=1\tx=9\ty=12\tcount=0\nsummary\tB=16\n";
        let after = mutate(before);
        assert_eq!(
            after,
            "row\tB=16\tk=1\tx=10\ty=12\tcount=0\nsummary\tB=16\n"
        );
    }

    #[test]
    fn independent_group_law_has_frozen_generator_order() {
        let g = Point { x: 0, y: 81538 };
        assert!(on(g));
        assert_eq!(group(Some(g), Some(neg(g))), None);
        assert_eq!(scalar(g, N), None);
        assert_ne!(scalar(g, N / 37), None);
        assert_ne!(scalar(g, N / 3541), None);
    }
}

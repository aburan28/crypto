//! Enumerate the connected component of the first new completion.
//! A move exchanges exactly one class while keeping all targets covered.
use std::collections::{BTreeMap, HashSet};
const N: usize = 31792;
const FIRST: usize = 15504;
const ROWS: usize = 2137;
const SIZE: usize = 34;
type State = [u16; SIZE];
type Partners = Vec<(usize, u64)>;

fn possible(conditional: &[(usize, u64)], addition: usize, deleted: u64) -> bool {
    conditional
        .iter()
        .any(|&(x, b)| x == addition && b != deleted)
}
fn intersect(cover: &mut u64, x: u64, y: u64) {
    *cover &= x | y;
}

fn main() {
    let mut owners = vec![vec![]; N];
    let mut singles = vec![vec![]; ROWS];
    let mut matrix = vec![[0u64; 255]; ROWS];
    let data = std::fs::read_to_string("top/support-4.tsv").unwrap();
    assert_eq!(data.lines().count(), ROWS + 1);
    for (i, line) in data.lines().skip(1).enumerate() {
        let mut fields = line.split('\t');
        assert_eq!(fields.next().unwrap().parse::<usize>().unwrap(), i + 1);
        for word in fields.nth(1).unwrap().split(';') {
            let mut ids = word.split(',').map(|s| s.parse::<usize>().unwrap());
            let x = ids.next().unwrap();
            let y = ids.next().unwrap_or(x);
            assert!(FIRST <= x && x <= y && y < N && ids.next().is_none());
            owners[x].push((i, y));
            if x != y {
                owners[y].push((i, x));
            } else {
                singles[i].push(x);
                matrix[i][(x - FIRST) / 64] |= 1 << ((x - FIRST) % 64);
            }
        }
    }
    let seeds = (0..4)
        .map(|i| {
            let v = std::fs::read_to_string(format!("repaired-{i}/witness")).unwrap();
            let mut a: State = v
                .split_whitespace()
                .map(|j| j.parse().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            a.sort_unstable();
            assert!(a.windows(2).all(|w| w[0] < w[1]));
            a
        })
        .collect::<Vec<_>>();
    let required = std::fs::read_to_string("retained")
        .unwrap()
        .split_whitespace()
        .map(|j| j.parse::<u16>().unwrap())
        .collect::<Vec<_>>();
    let mut queue = vec![seeds[0]];
    let mut seen = HashSet::from([seeds[0]]);
    let mut mask = vec![0u64; N];
    let mut critical = [!0u64; ROWS];
    let mut conditional = vec![Partners::new(); ROWS];
    let mut touched = Vec::<usize>::new();
    let mut required_rows = vec![vec![]; SIZE];
    let mut mark = vec![0u64; N];
    let mut step = 0;
    let mut cursor = 0;
    let mut edges = 0u64;
    let mut common = seeds[0].to_vec();
    let mut layer = 0;
    let mut boundary = 1;
    let mut histogram = BTreeMap::new();
    let mut layers = BTreeMap::new();
    let mut min_degree = usize::MAX;
    let mut max_degree = 0;
    while cursor < queue.len() {
        if cursor == boundary {
            layer += 1;
            boundary = queue.len();
        }
        let v = queue[cursor];
        cursor += 1;
        *layers.entry(layer).or_insert(0usize) += 1;
        common.retain(|j| v.binary_search(j).is_ok());
        let count = required
            .iter()
            .filter(|j| v.binary_search(j).is_ok())
            .count();
        *histogram.entry(count).or_insert(0usize) += 1;
        critical.fill(!0);
        for r in &mut required_rows {
            r.clear();
        }
        for i in touched.drain(..) {
            conditional[i].clear();
        }
        for (p, &j) in v.iter().enumerate() {
            mask[j as usize] = 1 << p;
        }
        // A deletion loses a row exactly when its bit occurs in every
        // currently selected support of that row.
        for (p, &j) in v.iter().enumerate() {
            for &(i, k) in &owners[j as usize] {
                if mask[k] != 0 {
                    intersect(&mut critical[i], 1 << p, mask[k]);
                } else {
                    if conditional[i].is_empty() {
                        touched.push(i);
                    }
                    conditional[i].push((k, 1 << p));
                }
            }
        }
        for (i, &b) in critical.iter().enumerate() {
            assert_ne!(b, !0, "invalid dictionary");
            let mut x = b;
            while x != 0 {
                required_rows[x.trailing_zeros() as usize].push(i);
                x &= x - 1;
            }
        }
        let mut degree = 0;
        for (p, req) in required_rows.iter_mut().enumerate() {
            assert!(!req.is_empty(), "removable slot {} in {v:?}", v[p]);
            let ix = req
                .iter()
                .enumerate()
                .min_by_key(|&(_, &i)| singles[i].len())
                .unwrap()
                .0;
            req.swap(0, ix);
            let i = req[0];
            step += 1;
            let deleted = 1u64 << p;
            // Intersect all one-addition options. A joint edge needs a partner
            // surviving this specific deletion. Test each candidate at most once.
            for j in singles[i].iter().copied().chain(
                conditional[i]
                    .iter()
                    .filter(|(_, m)| *m != deleted)
                    .map(|&(x, _)| x),
            ) {
                if mask[j] != 0 || mark[j] == step {
                    continue;
                }
                mark[j] = step;
                let off = (j - FIRST) / 64;
                let bit = 1 << ((j - FIRST) % 64);
                if req[1..]
                    .iter()
                    .all(|&r| matrix[r][off] & bit != 0 || possible(&conditional[r], j, deleted))
                {
                    degree += 1;
                    let mut sol = v;
                    sol[p] = j as u16;
                    sol.sort_unstable();
                    if seen.insert(sol) {
                        queue.push(sol);
                    }
                }
            }
        }
        for &j in &v {
            mask[j as usize] = 0;
        }
        min_degree = min_degree.min(degree);
        max_degree = max_degree.max(degree);
        edges += degree as u64;
    }
    assert!(seeds.iter().all(|s| seen.contains(s)));
    assert_eq!(edges % 2, 0);
    println!(
        "COMPONENT states={cursor} swaps={} deletions={step} degree={min_degree}..{max_degree}",
        edges / 2
    );
    println!("DISTANCE {layers:?}");
    println!("RETAINED {histogram:?}");
    println!("COMMON {common:?}");
}
#[test]
fn joint_deletion() {
    let mut b = !0;
    intersect(&mut b, 1, 2);
    assert_eq!(b, 3);
    intersect(&mut b, 2, 4);
    assert_eq!(b, 2);
    intersect(&mut b, 8, 8);
    assert_eq!(b, 0);
}
#[test]
fn surviving_partner() {
    assert!(!possible(&[(70, 2)], 70, 2));
    assert!(possible(&[(70, 2), (70, 8)], 70, 2));
    assert!(!possible(&[(70, 2), (71, 8)], 70, 2));
}

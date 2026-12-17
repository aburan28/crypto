// Finite histogram cover. No group elements or input stream.
use std::collections::{BTreeMap, HashMap};
type H = [usize; 4];

fn hist(c: usize, n: usize) -> Vec<H> {
    let mut v = vec![];
    for i in 0..=n {
        for j in 0..=n - i {
            for k in 0..=n - i - j {
                let a = [i, j, k, n - i - j - k];
                if a[c..].iter().sum::<usize>() == 0 {
                    v.push(a);
                }
            }
        }
    }
    v
}
fn choose(n: u64, k: u64) -> u64 {
    (1..=k).fold(1, |s, i| s * (n + 1 - i) / i)
}
fn weight(h: H, b: H) -> u64 {
    (0..4)
        .map(|i| {
            let d = h[i] as u64;
            if d == 0 {
                return 1;
            }
            (1..=d)
                .map(|t| (1u64 << t) * choose(b[i] as u64, t) * choose(d - 1, t - 1))
                .sum()
        })
        .product()
}
fn cost(mask: u64, w: &[u64]) -> u64 {
    w.iter()
        .enumerate()
        .filter(|(i, _)| mask >> i & 1 == 1)
        .map(|(_, v)| v)
        .sum()
}

struct Problem<'a> {
    candidates: Vec<u64>, // legal four-histograms per seven-histogram
    covers: Vec<u128>,    // transposed incidence
    weights: &'a [u64],
    memo: HashMap<u128, (u64, u64)>,
}
impl Problem<'_> {
    fn best(&mut self, missing: u128) -> (u64, u64) {
        if missing == 0 {
            return (0, 0);
        }
        if let Some(&v) = self.memo.get(&missing) {
            return v;
        }
        let mut options = u64::MAX;
        let mut bits = missing;
        while bits != 0 {
            let a = self.candidates[bits.trailing_zeros() as usize];
            if a.count_ones() < options.count_ones() {
                options = a;
            }
            if options.count_ones() == 1 {
                break;
            }
            bits &= bits - 1;
        }
        let mut result = (u64::MAX, 0);
        while options != 0 {
            let j = options.trailing_zeros() as usize;
            options &= options - 1;
            let (u, v) = self.best(missing & !self.covers[j]);
            result = result.min((u + self.weights[j], v | (1 << j)));
        }
        self.memo.insert(missing, result);
        result
    }
}

fn solve(c: usize) {
    let b: H = std::array::from_fn(|i| {
        if i < c {
            486 / c + usize::from(i < 486 % c)
        } else {
            0
        }
    });
    let l = hist(c, 3);
    let r = hist(c, 4);
    let all = hist(c, 7);
    let w: Vec<_> = l.iter().map(|h| weight(*h, b)).collect();
    let v: Vec<_> = r.iter().map(|h| weight(*h, b)).collect();
    assert_eq!(w.iter().sum::<u64>(), 153_056_304 - 972);
    assert_eq!(v.iter().sum::<u64>(), weight([4, 0, 0, 0], [486, 0, 0, 0]));
    let must = |xs: &[H]| {
        xs.iter()
            .enumerate()
            .filter(|(_, h)| h.iter().filter(|x| **x != 0).count() == 1)
            .fold(0u64, |m, (i, _)| m | (1 << i))
    };
    let full = (1u128 << all.len()) - 1;
    let mut incidences = vec![];
    for (i, a) in l.iter().enumerate() {
        for (j, d) in r.iter().enumerate() {
            let h = std::array::from_fn(|k| a[k] + d[k]);
            let pos = all.binary_search(&h).unwrap();
            incidences.push((i, j, pos));
        }
    }
    let mut by_left = BTreeMap::new();
    let mut examined = 0;
    let mut feasible = 0;
    let forced = must(&l);
    for left in 0..1u64 << l.len() {
        if left & forced != forced {
            continue;
        }
        examined += 1;
        let mut p = Problem {
            candidates: vec![0; all.len()],
            covers: vec![0; r.len()],
            weights: &v,
            memo: HashMap::new(),
        };
        for &(i, j, pos) in &incidences {
            if left >> i & 1 == 1 {
                p.candidates[pos] |= 1 << j;
                p.covers[j] |= 1 << pos;
            }
        }
        if p.candidates.contains(&0) {
            continue;
        }
        feasible += 1;
        let (value, right) = p.best(full);
        assert_eq!(value, cost(right, &v));
        assert_eq!(right & must(&r), must(&r));
        // Independent check of every total by componentwise subtraction.
        for h in &all {
            assert!(l.iter().enumerate().any(|(i, a)| {
                if left >> i & 1 == 0 || (0..c).any(|k| a[k] > h[k]) {
                    return false;
                }
                let d = std::array::from_fn(|k| h[k] - a[k]);
                right >> r.binary_search(&d).unwrap() & 1 == 1
            }));
        }
        if c <= 3 {
            let brute = (0..1u64 << r.len())
                .filter(|m| *m & must(&r) == must(&r))
                .filter(|m| p.candidates.iter().all(|x| x & m != 0))
                .map(|m| (cost(m, &v), m))
                .min()
                .unwrap();
            assert_eq!((value, right), brute);
        }
        let entry = by_left.entry(cost(left, &w)).or_insert((u64::MAX, 0, 0));
        *entry = (*entry).min((value, left, right));
    }
    let mut last = u64::MAX;
    for (three, (four, left, right)) in by_left {
        if four >= last {
            continue;
        }
        last = four;
        let probes = three + 972;
        let keys = (four + 472392) / 2;
        let bytes = 4 * (keys + (1 << 29) + 1);
        let fits = bytes <= (16u64 << 30) && keys <= u32::MAX as u64;
        println!("{c},{examined},{feasible},{left:x},{right:x},{three},{four},{probes},{keys},{bytes},{fits}");
    }
}

fn main() {
    println!("colors,left_examined,left_feasible,left_hex,right_hex,norm3,norm4,probes,proposed_pairs,index_bytes,within_16gib");
    for c in 1..=4 {
        solve(c);
    }
}

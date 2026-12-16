// Built after the fixed small-curve census in the residue study.
use std::collections::BTreeSet;
fn trial(p: i64) {
    let (b, x, chi) = fixture(p);
    let r = x.len();
    let mut labels = (1..=r / 2).collect::<Vec<_>>();
    labels.sort_by_key(|&i| x[i]);
    let axes = &labels[..5];
    let a: Vec<_> = axes.iter().flat_map(|&i| [i, r - i]).collect();
    let mut legal = vec![false; r];
    for &i in &a {
        legal[i] = true;
    }
    for _ in 1..7 {
        let mut next = vec![false; r];
        for i in 1..r {
            if legal[i] {
                for &j in &a {
                    if x[i] != x[j] {
                        next[(i + j) % r] = true;
                    }
                }
            }
        }
        legal = next;
    }
    let mut five = vec![0];
    for &u in axes {
        five = five
            .into_iter()
            .flat_map(|i| [(i + u) % r, (i + r - u) % r])
            .collect();
    }
    five.sort_unstable();
    five.dedup();
    let mut shifts = BTreeSet::new();
    for &i in &a {
        for &j in &a {
            shifts.insert((i + j) % r);
        }
    }
    let mut tested = 0;
    for &i in &five {
        for &u in &shifts {
            let v = (i + u) % r;
            if v != 0 {
                assert!(legal[v]);
                tested += 1;
            }
        }
    }
    // (x−x_1)/(x−x_2) and (x−x_3)/(x−x_4).
    // Infinity has value +1 for both ratios.
    let label = |i: usize| {
        let f = |j: usize| {
            if i == 0 {
                1
            } else {
                chi[(x[i] - x[j]).rem_euclid(p) as usize]
            }
        };
        let u = f(1) * f(2);
        let v = f(3) * f(4);
        [u, v, u * v]
    };
    let scores: Vec<_> = (0..r).map(label).collect();
    let mut pairs = vec![];
    for &u in &shifts {
        for &v in &shifts {
            let delta = u.abs_diff(v);
            // All odd places are at signed indices 1..4. Two successive
            // overlaps have circular displacement at most 16.
            if u < v && delta.min(r - delta) > 16 && pairs.len() < 16 {
                pairs.push((u, v));
            }
        }
    }
    assert!(!pairs.is_empty());
    let mut rows = vec![];
    for &(u, v) in &pairs {
        for s in 0..3 {
            for t in 0..3 {
                let mut odd = vec![false; r];
                for (i, k) in [(u, s), (v, t)] {
                    for j in 0..r {
                        odd[j] ^= scores[(i + j) % r][k] == 0;
                    }
                }
                let col: Vec<i64> = (0..r)
                    .map(|j| scores[(j + u) % r][s] * scores[(j + v) % r][t])
                    .collect();
                rows.push((odd, col));
            }
        }
    }
    let mut square = 0;
    let mut checked = 0;
    for (a, xs) in &rows {
        for (b, ys) in &rows {
            let branch = a.iter().zip(b).filter(|(x, y)| x != y).count() as i64;
            if branch == 0 {
                square += 1;
                continue;
            }
            let total: i64 = xs.iter().zip(ys).map(|(x, y)| x * y).sum();
            let exc = xs
                .iter()
                .zip(ys)
                .filter(|(x, y)| **x == 0 || **y == 0)
                .count() as i64;
            assert!(exc <= 32);
            let excess = (total.abs() - exc).max(0);
            assert!(excess * excess <= (branch + 2) * (branch + 2) * p);
            checked += 1;
        }
    }
    assert!(square <= 81 * pairs.len());
    let mut counts = [0; 4];
    for j in 1..r {
        let [u, v, _] = scores[j];
        if legal[j] && u * v != 0 {
            counts[usize::from(u > 0) * 2 + usize::from(v > 0)] += 1;
        }
    }
    println!(
        "{p},{b},{r},{},{},{tested},{},{square},{checked},{}",
        shifts.len(),
        five.len(),
        pairs.len(),
        counts.iter().min().unwrap()
    );
}
fn main() {
    println!("p,b,order,shifts,five,nonzero_pairs,separated_sample,even_products,odd_products,min_pattern_hits");
    for p in [101, 503, 1009] {
        trial(p);
    }
}

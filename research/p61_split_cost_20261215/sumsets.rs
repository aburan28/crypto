// Exhaustive checks for symmetric subsets of small cyclic groups only.
mod signed;

#[derive(Default)]
struct Totals {
    bases: u128,
    ratios: u128,
    strict: u128,
    positions: u128,
    empty: u128,
    misses: u128,
    visits: u128,
}

fn check(r: usize, labels: &[usize], z: &mut Totals) {
    let b = labels.len() as u128;
    let d = signed::rows(b);
    let n = b + 1;
    let domain = r as u128 - 1;
    let mut rank = vec![vec![0usize]];
    z.bases += 1;
    for k in 1..=7 {
        let mut seen = vec![false; r];
        for &x in &rank[k - 1] {
            for &y in labels {
                seen[(x + y) % r] = true;
                seen[(x + r - y) % r] = true;
            }
        }
        let next: Vec<_> = (0..r).filter(|&x| seen[x]).collect();
        let lhs = rank[k - 1].len() as u128 * d[k];
        let rhs = next.len() as u128 * d[k - 1];
        assert!(lhs >= rhs);
        z.ratios += 1;
        z.strict += u128::from(lhs > rhs);
        rank.push(next);
    }

    let h = rank[7].iter().filter(|&&x| x != 0).count() as u128;
    let s = d[7].min(domain);
    assert!(0 < h && h <= s);
    z.empty += u128::from(h < domain);
    for j in 1..=6 {
        let left = &rank[j];
        let right = &rank[7 - j];
        let m = right.len() as u128;
        let mut found = 0;
        let mut visits = 0;
        let mut miss_visits = 0;
        for x in 1..r {
            let mut cost = 0u128;
            let hit = left.iter().any(|&u| {
                cost += 1;
                right.binary_search(&((x + r - u) % r)).is_ok()
            });
            assert_eq!(hit, rank[7].binary_search(&x).is_ok());
            visits += cost;
            if hit {
                found += 1;
            } else {
                miss_visits += cost;
                z.misses += 1;
            }
            z.positions += 1;
        }
        assert_eq!(found, h);
        assert_eq!(miss_visits, (domain - h) * left.len() as u128);
        assert!(miss_visits * d[7] >= h * (domain - s) * d[j]);
        assert!(2 * m * visits >= h * (2 * domain - s + m));
        z.visits += visits;

        if j == 1 {
            // Multiply by h to clear the per-hit denominator, then square
            // the AM-GM inequality. The table is paid once for n hits.
            let f = 2 * b;
            assert_eq!(left.len() as u128, f);
            let paid = m * h + n * miss_visits + n * f * h;
            assert!(paid * paid * d[7] >= 4 * d[6] * n * domain * f * h * h);
        }
    }
}

fn main() {
    println!("order,bases,ratios,strict,split_inputs,bases_with_misses,misses,visits");
    for r in (5..=21).step_by(2).chain([61, 101, 257]) {
        let mut z = Totals::default();
        if r <= 21 {
            for mask in 1usize..(1 << (r / 2)) {
                if mask.count_ones() < 2 {
                    continue;
                }
                let labels: Vec<_> = (1..=r / 2)
                    .filter(|&j| mask & (1 << (j - 1)) != 0)
                    .collect();
                check(r, &labels, &mut z);
            }
        } else {
            for labels in [&[1, 2][..], &[1, 4], &[1, 2, 3], &[1, 4, 9]] {
                check(r, labels, &mut z);
            }
            assert!(z.empty > 0 && z.misses > 0);
        }
        assert_eq!(z.positions, 6 * z.bases * (r - 1) as u128);
        println!("{r},{},{},{},{},{},{},{}",
            z.bases, z.ratios, z.strict, z.positions, z.empty, z.misses, z.visits);
    }
}

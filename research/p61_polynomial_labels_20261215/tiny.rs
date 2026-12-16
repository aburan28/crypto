//! Exhaustive signed-subset collision checks in small additive cyclic groups.
//! Every coefficient vector is included, even for a noninjective label map.

#[derive(Clone, Copy)]
struct Fixture {
    p: usize,
    r: usize,
    h: usize,
    m: usize,
}

fn choose(n: usize, k: usize) -> u128 {
    if k > n {
        return 0;
    }
    (1..=k).fold(1, |v, i| v * (n + 1 - i) as u128 / i as u128)
}

#[derive(Default)]
struct Totals {
    seeds: u128,
    duplicates: u128,
    checked: u128,
    proper_support: u128,
    words: u128,
    identity: u128,
    variance: u128,
}

// After multiplication by p^(2m), the powers of (r-1) cancel and
// beta^(2m-j) rho^(2(m-j)) (1+rho)^j contributes [p(r-2)]^j.
fn moment(f: Fixture) -> u128 {
    let Fixture { p, r, h, m } = f;
    let base = (p * (r - 2)) as u128;
    (r - 1) as u128
        * choose(h, m)
        * (0..=m)
            .map(|j| choose(m, j) * choose(h - m, m - j) * base.pow(j as u32))
            .sum::<u128>()
}

fn enumerate(f: Fixture, coefficients: usize) -> Totals {
    let Fixture { p, r, h, m } = f;
    assert!(m <= h && h <= p && p <= 7 && r <= 13 && (r - 1) / 2 <= p);
    let mut totals = Totals::default();
    let subsets: Vec<_> = (0usize..1 << h)
        .filter(|mask| mask.count_ones() as usize == m)
        .map(|mask| (0..h).filter(|&i| mask & (1 << i) != 0).collect::<Vec<_>>())
        .collect();
    assert_eq!(subsets.len() as u128, choose(h, m));
    for seed in 0..p.pow(coefficients as u32) {
        let mut x = [0usize; 7];
        let mut code = seed;
        for _ in 0..coefficients {
            let c = code % p;
            code /= p;
            for (i, y) in x[..h].iter_mut().enumerate() {
                *y = (*y * i + c) % p;
            }
        }
        let mut seen = [false; 7];
        let mut duplicate = false;
        let mut b = 0usize;
        for &y in &x[..h] {
            duplicate |= seen[y];
            seen[y] = true;
            b += usize::from(y < (r - 1) / 2);
        }
        // Subsets refer to indices, so coincident coordinates still contribute
        // separately to the unconditional moment.
        let mut counts = [0u128; 13];
        for indices in &subsets {
            if indices.iter().any(|&i| x[i] >= (r - 1) / 2) {
                continue;
            }
            for signs in 0..1 << m {
                let mut sum = 0;
                for (j, &i) in indices.iter().enumerate() {
                    let point = x[i] + 1;
                    sum += if signs & (1 << j) == 0 { point } else { r - point };
                }
                counts[sum % r] += 1;
            }
        }
        let w: u128 = counts.iter().sum();
        assert_eq!(w, choose(b, m) << m);
        let v = r as u128 * counts.iter().map(|c| c * c).sum::<u128>() - w * w;
        totals.seeds += 1;
        totals.duplicates += u128::from(duplicate);
        totals.words += w;
        totals.identity += counts[0];
        totals.variance += v;
        if !duplicate && b >= m {
            let support = counts[1..r].iter().filter(|&&c| c != 0).count() as u128;
            let order = r as u128;
            let arity = m as u128;
            // Clear the denominator of J exactly.
            let mj = arity * w - (choose(b, m - 1) << (m - 1));
            assert!(mj > 0 && arity * (w - counts[0]) >= mj);
            assert!(
                arity * arity * (order - 1) * support * v
                    >= order * (order - 1 - support) * mj * mj
            );
            totals.checked += 1;
            totals.proper_support += u128::from(support < order - 1);
        }
    }
    totals
}

fn main() {
    println!("p,r,h,m,degree_cap,seeds,duplicate_seeds,injective_checked,proper_support_checked,total_words,total_identity,total_v,expected_v,lower_degree_seeds,lower_degree_v_scaled,lower_degree_mismatch");
    let mut failed_lower = false;
    let mut proper = [false; 4];
    for (p, r, h, m) in [
        (5, 7, 4, 2),
        (7, 11, 5, 2),
        (7, 11, 5, 3),
        (7, 11, 6, 3),
        (7, 11, 7, 3),
    ] {
        let f = Fixture { p, r, h, m };
        let full = enumerate(f, 2 * m);
        let lower = enumerate(f, 2 * m - 1);
        let expected = moment(f);
        assert_eq!(full.variance, expected);
        assert!(full.duplicates > 0 && full.checked > 0);
        let scaled = lower.variance * p as u128;
        let mismatch = scaled != expected;
        if h < 2 * m {
            // Even the smaller coefficient space covers all h label values.
            assert!(!mismatch);
        }
        failed_lower |= h > 2 * m && mismatch;
        proper[m] |= full.proper_support > 0;
        println!(
            "{p},{r},{h},{m},{},{},{},{},{},{},{},{},{},{},{},{}",
            2 * m - 1, full.seeds, full.duplicates, full.checked, full.proper_support,
            full.words, full.identity, full.variance, expected, lower.seeds, scaled, mismatch
        );
    }
    assert!(failed_lower && proper[2] && proper[3]);
}

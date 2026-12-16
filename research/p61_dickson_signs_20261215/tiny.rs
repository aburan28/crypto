// Independent tiny checks of the limited independence law, parity
// cancellations for translated labels and the quadratic score inequality.
fn polynomial_check() {
    let mut settings = 0u64;
    let mut tuples = 0u64;
    let mut counter = 0;
    for (p, k) in [(5usize, 2usize), (7, 3), (11, 4)] {
        let count = p.pow(k as u32);
        let masks: Vec<_> = (0usize..1 << p)
            .filter(|m| m.count_ones() as usize == k)
            .collect();
        let mut seen = vec![vec![false; count]; masks.len()];
        let mut extra = vec![false; count * p];
        for coeff in 0..count {
            let at = |i: usize| {
                let (mut terms, mut power, mut v) = (coeff, 1, 0);
                for _ in 0..k {
                    v = (v + power * (terms % p)) % p;
                    terms /= p;
                    power = power * i % p;
                }
                v
            };
            let row: Vec<_> = (0..p).map(at).collect();
            let encode = |m: usize| {
                row.iter().enumerate().fold(
                    0,
                    |v, (i, &x)| if (m >> i) & 1 != 0 { v * p + x } else { v },
                )
            };
            for (&m, tab) in masks.iter().zip(&mut seen) {
                let key = encode(m);
                assert!(!tab[key]);
                tab[key] = true;
                tuples += 1;
            }
            extra[encode((1 << (k + 1)) - 1)] = true;
            settings += 1;
        }
        assert!(seen.iter().flatten().all(|&v| v));
        counter += extra.iter().filter(|&&v| !v).count();
    }
    assert!(counter > 0);
    println!("polynomials,{settings}\nordered_projections,{tuples}\nmissing_one_more,{counter}");
}

fn probability_check() {
    let mut distributions = 0;
    let mut tests = 0;
    let mut biased = 0;
    for s in 2usize..=5 {
        for id in 0..5usize.pow(s as u32) {
            let mut k = id;
            let w: Vec<_> = (0..s)
                .map(|_| {
                    let a = k % 5 + 1;
                    k /= 5;
                    a
                })
                .collect();
            let total: usize = w.iter().sum();
            let z: Vec<_> = w.iter().map(|&a| (a * s).min(2 * total)).collect();
            let mean: usize = w.iter().zip(&z).map(|(a, b)| a * b).sum();
            assert!(mean >= total * total);
            // Without truncation and repeat accounting a first batch
            // can put much less than n/s mass on its set of values.
            for mask in 0..s.pow(3) {
                let seq = [mask % s, (mask / s) % s, mask / s.pow(2)];
                let mut seen = vec![false; s];
                let (mut mass, mut points, mut sum) = (0, 0, 0);
                for x in seq {
                    sum += z[x];
                    if !seen[x] {
                        mass += w[x];
                        points += 1;
                        seen[x] = true;
                    }
                }
                assert!(sum <= s * mass + 2 * total * (3 - points));
                biased += usize::from(s * mass < 3 * total && points == 3);
                tests += 1;
            }
            distributions += 1;
        }
    }
    assert!(biased > 0);
    println!("weight_vectors,{distributions}\nfirst_batches,{tests}\nlow_mass_distinct,{biased}");
}

fn parity_check() {
    let mut families = 0;
    let mut matched = 0u64;
    let mut unsound = 0u64;
    let mut pairs = 0;
    for r in [7usize, 11, 13, 17] {
        let shift = |mask: usize, k: usize| ((mask << k) | (mask >> (r - k))) & ((1 << r) - 1);
        // Two independent even supports, including intersecting ones
        // and distinct translates of the same subset.
        let masks: Vec<_> = (1usize..1 << r.min(7))
            .filter(|m| matches!(m.count_ones(), 2 | 4))
            .collect();
        for (ix, &a) in masks.iter().enumerate() {
            for &b in &masks[..ix] {
                let labels = [a, b, a ^ b];
                let touch: Vec<_> = (0..r).map(|i| shift(a | b, i)).collect();
                let mut separated = vec![];
                let mut all = vec![];
                for i in 0..r {
                    for j in 0..i {
                        let ok = touch.iter().all(|z| z & touch[i] == 0 || z & touch[j] == 0);
                        if ok {
                            pairs += 1;
                        }
                        for s in labels {
                            for t in labels {
                                let row = (shift(s, i), shift(t, j));
                                all.push(row);
                                if ok {
                                    separated.push(row);
                                }
                            }
                        }
                    }
                }
                let same = |&(c, d): &(usize, usize), &(e, f): &(usize, usize)| {
                    (c == e && d == f) || (c == f && d == e)
                };
                let mut signatures = std::collections::BTreeMap::new();
                for &row in &all {
                    let prev = signatures.entry(row.0 ^ row.1).or_insert(row);
                    unsound += u64::from(!same(&row, prev));
                }
                for x in &separated {
                    let mut count = 0;
                    for y in &separated {
                        if x.0 ^ x.1 == y.0 ^ y.1 {
                            assert!(same(x, y));
                            count += 1;
                        }
                    }
                    assert!((1..=9).contains(&count));
                    matched += count;
                }
                families += 1;
            }
        }
    }
    assert!(unsound > 0 && matched > 0 && pairs > 0);
    println!("label_families,{families}\nseparated_pairs,{pairs}\nmatched_products,{matched}\nunseparated_mismatches,{unsound}");
}

fn score_check() {
    let mut rows = 0;
    let mut tight = 0;
    for f in 2usize..=6 {
        let edges: Vec<_> = (0..f).flat_map(|i| (0..i).map(move |j| (i, j))).collect();
        for mask in 0usize..1 << edges.len() {
            let n = mask.count_ones() as i64;
            for hits in 0usize..1 << f {
                for d in [1i64, 2, 4] {
                    let t = |i: usize| d * ((hits >> i) & 1) as i64 - 1;
                    let z: i64 = edges
                        .iter()
                        .enumerate()
                        .filter(|(k, _)| mask >> k & 1 != 0)
                        .map(|(_, &(a, b))| t(a) * t(b))
                        .sum();
                    let lo = n - d * (f as i64 - 1) * hits.count_ones() as i64;
                    assert!(z >= lo);
                    tight += usize::from(z == lo);
                    rows += 1;
                }
            }
        }
    }
    println!("pair_scores,{rows}\ntight_scores,{tight}");
}
fn main() {
    println!("quantity,value");
    polynomial_check();
    probability_check();
    parity_check();
    score_check();
}

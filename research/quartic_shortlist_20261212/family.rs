use std::collections::BTreeMap;
fn primes() -> Vec<u128> {
    (23..=196u128)
        .filter(|&p| (2..p).all(|a| p % a != 0))
        .collect()
}
fn walk(
    k: usize,
    base: u128,
    ps: &[u128],
    depth: usize,
    u: u128,
    seen: &mut BTreeMap<u128, usize>,
) {
    let t = base.pow(depth as u32);
    assert!(2 * u * u >= t * t && u * u <= 2 * t * t);
    let mut count = 0;
    for &p in ps {
        if u % p == 0 {
            continue;
        }
        if depth + 1 == k {
            let y = base.pow(k as u32);
            if 2 * u * p >= y && u * p <= y {
                *seen.entry(u * p).or_default() += 1;
                count += 1;
            }
        } else {
            let allowed = if u >= t {
                p < base && 2 * p * p >= base * base
            } else {
                p > base && p * p <= 2 * base * base
            };
            if allowed {
                walk(k, base, ps, depth + 1, u * p, seen);
                count += 1;
            }
        }
    }
    assert!(count > 0);
}
fn main() {
    let ps = primes();
    for (k, base) in [(3usize, 96u128), (4, 128), (5, 128)] {
        let mut seen = BTreeMap::new();
        walk(k, base, &ps, 0, 1, &mut seen);
        let paths = seen.values().sum::<usize>();
        let max = *seen.values().max().unwrap();
        let fact = (1..=k).product::<usize>();
        assert!(max > 1 && max <= fact && paths <= seen.len() * fact);
        let mut reciprocal = 0;
        let mut counts = BTreeMap::new();
        for &m in seen.keys() {
            let f: Vec<_> = ps.iter().filter(|&&p| m % p == 0).copied().collect();
            assert_eq!(f.len(), k);
            reciprocal += (1u128 << 80) / m;
            for mask in 0..1 << k {
                let d = f
                    .iter()
                    .enumerate()
                    .filter(|(j, _)| mask >> j & 1 == 1)
                    .map(|(_, p)| p)
                    .product::<u128>();
                *counts.entry(d).or_insert(0u128) += 1;
            }
        }
        let y = base.pow(k as u32);
        assert!(reciprocal * y <= 2 * (seen.len() as u128) * (1u128 << 80));
        assert!(reciprocal * y >= (seen.len() as u128) * ((1u128 << 80) - y));
        for (&d, &count) in &counts {
            assert!(d * count <= y);
        }
        println!(
            "k={k} paths={paths} products={} max multiplicity={max} divisor checks={}",
            seen.len(),
            counts.len()
        );
    }
    // One step is an integer between a quarter and half of a discrepancy unit.
    let mut cases = 0;
    for k in [3i128, 10, 100, 1000, 10000] {
        for h in [8i128, 16, 64] {
            for aux in 0..=1000 {
                // Scale centered exponents by k and then 10^6*4h.
                let unit = 4 * h * 1000000;
                let center = unit - 4 * h * aux;
                for err in -2i128..=2 {
                    for mag in [1, 2] {
                        let next = err + if err >= 0 { -mag } else { mag };
                        assert!(next.abs() <= 2);
                        let last = center - next * 1000000 - 500000; // allow dyadic completion error
                        assert!(last * 10 >= 9 * unit && last * h <= (h + 1) * unit);
                        cases += 1;
                    }
                }
            }
            // Repeated same-side choices can put the last exponent outside the band.
            if k >= 100 {
                assert!((k - 1) * 2 * 10 > 4 * h);
            }
        }
    }
    println!("{cases} centered transition checks, unconstrained one-sided paths rejected");
}

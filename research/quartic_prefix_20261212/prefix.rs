use std::collections::{BTreeMap, BTreeSet};
fn prime(x: u128) -> bool {
    (2..x).all(|p| x % p != 0)
}
fn prod(ps: &[u128], m: usize) -> u128 {
    ps.iter()
        .enumerate()
        .filter(|(i, _)| m >> i & 1 == 1)
        .map(|(_, x)| x)
        .product()
}
fn choose(n: usize, k: usize) -> u128 {
    (0..k).fold(1, |a, i| a * (n - i) as u128 / (i + 1) as u128)
}
fn main() {
    for start in [17u128, 71] {
        let ps: Vec<_> = (start..).filter(|x| prime(*x)).take(10).collect();
        let upper = ps[9];
        let lim = 1usize << ps.len();
        let cutoff = start.pow(3) + 1;
        let mut cells = BTreeMap::new();
        let mut prefixes = BTreeSet::new();
        let mut by_len = [0u128; 11];
        let mut rec = 0u128;
        let mut weighted = 0u128;
        let mut row = Vec::new();
        for mask in 1..lim {
            let p = prod(&ps, mask);
            let k = mask.count_ones() as usize;
            by_len[k] += 1;
            if k == 4 {
                row.push((mask, 1 + (p % 5)))
            }
            if p < cutoff || p > cutoff * upper {
                continue;
            }
            assert!(start.pow(k as u32) <= p && p <= upper.pow(k as u32));
            assert!(prefixes.insert(p));
            let b = cells.entry(k).or_insert(0u128);
            *b += 1;
            rec += (1u128 << 100) / p.pow(3);
            weighted += p;
        }
        for (k, &n) in by_len.iter().enumerate().skip(1) {
            assert_eq!(n, choose(10, k))
        }
        let mut bound = 0;
        for (&k, &c) in &cells {
            assert!(c <= choose(10, k));
            bound += choose(10, k);
            assert!(choose(10, k) * (1..=k as u128).product::<u128>() <= 10u128.pow(k as u32));
        }
        assert!(weighted <= bound * cutoff * upper);
        assert!(rec <= bound * ((1u128 << 100) / cutoff.pow(3)));
        let mut crossings = 0;
        let mut repeats = 0;
        let mut direct = 0u128;
        let mut regroup = BTreeMap::new();
        let mut total = 0;
        let mut left = 0;
        let mut retained = 0;
        let mut restricted = 0;
        let mut retained_left = 0;
        let mut both = 0;
        let mut product_sum = 0;
        let mut shared = 0;
        for &(m, w) in &row {
            total += w;
            if m & 1 == 1 {
                left += w
            }
            for &(n, v) in &row {
                let h = m & n;
                let z = 0b1111011110;
                let zm = m & z;
                let zn = n & z;
                product_sum += w * v * prod(&ps, zm) * prod(&ps, zn);
                if h == 0 {
                    retained += w * v;
                    if m & 1 == 1 {
                        retained_left += w * v
                    }
                    if h & 1 != 0 {
                        restricted += w * v
                    }
                }
                if h & 1 != 0 {
                    both += w * v
                }
                let low = 0b1110011101;
                let id = 0b1100000100;
                let x = |a| prod(&ps, a & low) * prod(&ps, a & id);
                let union = (m | n) & low;
                let level = x(m | n);
                assert_eq!(x(m) * x(n), level * x(h));
                assert!(x(h) <= prod(&ps, h).pow(2));
                if h & id != 0 {
                    shared += 1
                }
                if prod(&ps, union) < cutoff {
                    assert!(level < cutoff * cutoff);
                    continue;
                }
                let mut first = 1;
                for (i, q) in ps.iter().enumerate() {
                    if union >> i & 1 != 0 {
                        first *= q;
                    }
                    if first >= cutoff {
                        break;
                    }
                }
                assert!(prefixes.contains(&first));
                crossings += 1;
                if regroup.contains_key(&(first, zm, zn)) {
                    repeats += 1
                }
                direct += first * w * v;
                *regroup.entry((first, zm, zn)).or_insert(0u128) += w * v;
            }
        }
        let mut grouped = 0;
        let mut zmass = BTreeMap::new();
        for &(a, w) in &row {
            *zmass.entry(a & 0b1111011110).or_insert(0u128) += w;
        }
        for (&(p, a, b), &weight) in &regroup {
            assert!(weight <= zmass[&a] * zmass[&b]);
            grouped += weight * p;
        }
        assert_eq!(direct, grouped);
        let first_moment = zmass.iter().map(|(a, w)| prod(&ps, *a) * w).sum::<u128>();
        assert_eq!(product_sum, first_moment.pow(2));
        assert_eq!(both, left * left);
        assert_eq!(total, zmass.values().sum::<u128>());
        assert!(retained < total * total);
        assert!(retained > 0 && retained_left > 0 && restricted == 0);
        assert!(repeats > 0 && shared > 0);
        println!("primes {start}..{upper} lengths={cells:?} count={} binomial bound={bound} reciprocal cubes floor sum (2^100 units)={rec} weighted sum={weighted}",prefixes.len());
        println!("pairs={} crossings={crossings} repeated keys={repeats} common identity pairs={shared} regrouped weight={grouped}",row.len().pow(2));
    }
}

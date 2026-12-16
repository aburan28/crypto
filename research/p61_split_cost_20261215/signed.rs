// Count possible signed rows with exact length k after all cancellations.
// Independent formulas: choose a norm and support, or build the product with
// b-1 signed coordinates and two ordinary counts for the padding pair.
pub fn binomial(n: u128, k: u128) -> u128 {
    if k > n {
        return 0;
    }
    (1..=k).fold(1, |v, i| v * (n - i + 1) / i)
}

pub fn rows(b: u128) -> [u128; 8] {
    assert!(b > 0);
    // The two ordinary counts have k+1 possibilities at rank k.
    let mut count = std::array::from_fn(|k| k as u128 + 1);
    for _ in 1..b {
        let old = count;
        for k in 1..=7 {
            count[k] += 2 * old[..k].iter().sum::<u128>();
        }
    }
    for (k, &value) in count.iter().enumerate() {
        let k = k as u128;
        let mut by_norm = u128::from(k % 2 == 0);
        for d in 1..=k {
            if d % 2 != k % 2 {
                continue;
            }
            for i in 1..=d {
                by_norm += (1 << i) * binomial(b, i) * binomial(d - 1, i - 1);
            }
        }
        assert_eq!(value, by_norm);
    }
    count
}

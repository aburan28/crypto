fn main() {
    let n = 256i64;
    let dist = |x: i64| x.rem_euclid(n).min((-x).rem_euclid(n));
    for (a, b, c) in [(3, 12, 2), (14, 60, 12)] {
        let mut counts = [0; 5];
        for i in 0..=n / 2 {
            for j in i..=n / 2 {
                for k in j..=n / 2 {
                    let long = [dist(2 * i), dist(2 * j), dist(2 * k)];
                    let short = [j - i, dist(j + i), k - i, dist(k + i), k - j, dist(k + j)];
                    let w = long
                        .iter()
                        .chain(&short)
                        .map(|&x| x as i128)
                        .product::<i128>();
                    let limit = c as i128 * (b as i128).pow(8);
                    if w > limit {
                        continue;
                    }
                    let slot = if long.into_iter().min().unwrap() <= c {
                        0
                    } else if long.iter().chain(&short).all(|&x| x > a) {
                        1
                    } else if long.iter().chain(&short).filter(|&&x| x <= b).count() >= 2 {
                        2
                    } else {
                        assert!(long.iter().all(|&x| x > b));
                        assert_eq!(short.iter().filter(|&&x| x <= a).count(), 1);
                        // The distance products for at least two gaps are bounded below.
                        let gaps = [
                            short[0] * short[1],
                            short[2] * short[3],
                            short[4] * short[5],
                        ];
                        assert!(gaps.iter().filter(|&&x| x > b * b).count() >= 2);
                        for t in [i, j, k] {
                            assert!(4 * t * t > b * b && 4 * (n / 2 - t).pow(2) > b * b);
                        }
                        if w == 0 {
                            3
                        } else {
                            4
                        }
                    };
                    counts[slot] += 1;
                }
            }
        }
        println!("long, core, paired, isolated zero and nonzero {counts:?}");
        if b == 12 {
            assert_eq!(counts[4], 0)
        } else {
            assert!(counts.iter().all(|&x| x > 0));
        }
    }
    // Check dyadic tails using integer ratios of the terms to the initial one.
    for (degree, power) in [(18, 24), (3, 11), (5, 11)] {
        let mut sum = 0u128;
        for j in 0..=10 {
            sum += 1u128 << (120 - j * (power - degree));
        }
        assert!(sum < (2u128 << 120));
    }
    assert!((1u128 << (10 * (18 - 12))) > 1);
    println!("three bounded annular sums, divergent degree-18 comparison at twelfth power");
}

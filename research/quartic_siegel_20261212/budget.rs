// All exponents in common integer units. Avoid rounding at equality.
fn main() {
    // sqrt(8) > 2.82, sqrt(2)<1.42, sqrt(5)<2.24.
    let (h, j, k) = (282i64, 142i64, 224i64);
    assert!(h * h < 80000 && j * j > 20000 && k * k > 50000);
    assert!(2 * k + 100 < 2 * h && 2 * k + j / 2 < 2 * h);
    for e in [k, 200, 200 + j / 2, 100 + j] {
        assert!(e < h);
    }
    assert!(20 > 8); // (2 sqrt(5))^2 exceeds the single-power budget.
    let u = 2i64.pow(8) * 3 * 5i64.pow(8) * 7 * 7 * 11 * 11;
    let (b, o, g) = (u / 7, 3 * u / 22, 163 * u / 1176);
    let s = b - g;
    assert_eq!(s, 5 * u / 1176);
    assert_eq!(o, 3 * u / 2 - 10 * o);
    assert_eq!(b, u - 6 * b);
    assert_eq!(b, 3 * u / 2 - 19 * b / 2);
    assert!(2 * u - 10 * b > b && 3 * u / 2 - 10 * b < b);
    assert!(u - 6 * (b + 1) < b + 1 && o < g && g < b);
    assert!(69 * b < 10 * u && 64 * 15 * 10 + 14 * 15 < 10000 && 69 * 15 * 10 - 14 * 15 > 10000);
    assert!(73 * o < 10 * u);
    let (cut, alpha, beta, eta) = (u / 100, 157 * u / 1000, 43 * u / 50, u / 10000);
    for (t, y) in [
        (s, o - 63 * s / 110),
        (cut, o - 63 * cut / 110),
        (cut, o - 43 * cut / 50),
        (alpha, o - 43 * alpha / 50),
    ] {
        let costs = [
            y + 11 * t / 10,
            u - 6 * y - 26 * t / 5,
            3 * u / 2 - 10 * y - 26 * t / 5,
        ];
        assert!(y > 0 && y <= o);
        assert!(costs[1] > g && costs.iter().all(|&v| v >= g));
        if t == s {
            assert_eq!(costs[0], g);
            assert_eq!(costs[2], g);
        } else {
            assert!(costs.iter().all(|&v| v > g));
        }
    }
    assert!(u - 4 * alpha > 37 * u / 100 && u > 6 * alpha && u / 2 > 2 * alpha);
    assert!(8 * alpha > 9 * g);
    for a in [
        3 * u - 133 * beta / 100,
        5 * u / 2 - 277 * beta / 250,
        2 * u - beta / 2,
        3 * u / 2,
        u + 7 * eta + beta,
        u + 7 * u / 100 + alpha,
        u + 7 * u / 22 + alpha,
    ] {
        assert!(a < 2 * u - g);
    }
    println!("savings 3/22 < 163/1176 < 1/7, split 5/1176, terminal 157/1000");
    let primes = [7u128, 11, 13, 17];
    let members: Vec<_> = (0u32..16).filter(|m| m.count_ones() == 2).collect();
    let mut terms = 0;
    for &l in &members {
        for &r in &members {
            let mut z = 1u128;
            let mut gcd = 1;
            let mut high = 1;
            let mut low = [0; 4];
            for (i, &q) in primes.iter().enumerate() {
                let e = ((l >> i) & 1) + ((r >> i) & 1);
                z *= q.pow(e);
                if e == 2 {
                    gcd *= q;
                }
                if e > 0 {
                    high *= q.pow(4 * e - 1);
                    low[i] = 20 * e - 1;
                }
            }
            assert_eq!(high, z.pow(3) * gcd);
            for (i, q) in primes.iter().enumerate() {
                let mut v = z;
                let mut exponent = 0;
                while v % q == 0 {
                    v /= q;
                    exponent += 19;
                }
                assert_eq!(low[i], exponent + u32::from(gcd % q == 0));
            }
            // Expand each restored subset and every selected line occurrence.
            for t in 0..16 {
                if t & !(l & r) != 0 {
                    continue;
                }
                for a in 0..16 {
                    if a & !(l ^ t) != 0 {
                        continue;
                    }
                    for b in 0..16 {
                        if b & !(r ^ t) != 0 {
                            continue;
                        }
                        let mut h = 1;
                        let mut w = [0; 4];
                        for (i, &q) in primes.iter().enumerate() {
                            let e = 2 * ((t >> i) & 1) + ((a >> i) & 1) + ((b >> i) & 1);
                            if e > 0 {
                                h *= q.pow(4 * e - 1);
                                w[i] = 20 * e - 1;
                            }
                        }
                        assert!(h <= high && (0..4).all(|i| w[i] <= low[i]));
                        terms += 1;
                    }
                }
            }
        }
    }
    println!("pairs=36 expanded terms={terms}, both overlap costs matched");
}

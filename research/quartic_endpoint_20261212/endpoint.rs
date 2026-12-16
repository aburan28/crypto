fn main() {
    let z = 1_000_000_000i128;
    let s = 1_414_213_562i128;
    let r = 2_236_067_977i128;
    for (n, k) in [(s, 2), (r, 5)] {
        assert!(n * n < k * z * z && (n + 1).pow(2) > k * z * z);
    }
    let a = z + 2 * r;
    assert!((s + 1) * (2 * r + 2 + 2 * z) < 10 * z * z);
    assert!(4 * z + s + 1 < a);
    let lo = s * z / (a + 2);
    let hi = (s + 1) * z / a + 1;
    for d in [lo, hi] {
        let den = 11 * z - 2 * d;
        let u = den * 2 * z * 7 * 11 * 27 * 1_000_000;
        let b = u / (2 * den) * (3 * z);
        let k = u / den * (z - 2 * d);
        let seven = |y: i128| (10 * z - 2 * d) * y / z;
        assert_eq!(3 * u / 2 - seven(b), b);
        assert_eq!(u - k, seven(k) + u / z * 2 * d);
        assert!(3 * u / 2 - seven(b + z) < b);
        assert!(seven(k) + 4 * u > u - k); // radius without log correction
        assert!(u - 6 * b < b); // raw eight
        assert!(14308714 * u < b * 100000000 && b * 100000000 < 14308716 * u);
        assert!(b > u / 7 + 2 * (b - u / 7) / 11);
        // Local exponents for a singleton and a shared prime, in units of 1/z.
        for (single, pair, overlap) in [
            (29 * z / 10, 69 * z / 10, 11 * z / 10),
            (5 * z - d, 10 * z - d, d),
        ] {
            assert_eq!(pair - 2 * single, overlap);
            assert!(pair > 2 * single && single > 0);
        }
        assert_eq!(2 * 29 + 11 - 10, 59);
        let cut = u / 500;
        let eight = |t: i128| u - 59 * (b - 6 * t / 5) / 10 - 31 * t / 3;
        for divisor in [100, 22] {
            for t in [0, cut] {
                let y = b - 6 * t / 5;
                assert!(y > 0 && 69 * y * divisor < 1000 * u);
                assert_eq!(y + 4 * t / 3, b + 2 * t / 15);
                assert!(eight(t) > b + u / 200);
                assert!(3 * u / 2 - seven(y) - 31 * t / 3 >= b + t);
                assert!(2 * u - 10 * y - 58 * t / 9 > b);
            }
            assert!(eight(u / 25) < b);
            for t in [cut, u / 25] {
                assert!(u / 7 + 2 * t / 9 > b);
            }
            for t in [u / 25, 81 * u / 500] {
                let y = 3 * u / 22 - 21 * t / 25;
                assert!(y > 0 && 73 * y * divisor < 1000 * u);
                assert!(
                    3 * u / 22 + 13 * t / 50 > b
                        && u - 18 * u / 22 - 4 * t / 25 > b
                        && 3 * u / 22 + 16 * t / 5 > b
                );
            }
            let max = 232 * u / 125;
            for v in [
                139 * u / 75,
                18135 * u / 10000,
                1847 * u / 1000,
                1373 * u / 1000,
                885 * u / 1000,
                2 * u - 18 * u / 125,
                u + 7 * u / divisor + 81 * u / 500,
            ] {
                assert!(v <= max);
            }
            assert!(max < 2 * u - b);
        }
        println!(
            "delta endpoint {d}/{z} eight margin at cut > {} ppm",
            (eight(cut) - b) * 1_000_000 / u
        );
    }
    println!("0.14308714 < b < 0.14308716; both lists, log equality and negative controls pass");
}

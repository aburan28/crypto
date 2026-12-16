fn main() {
    let z = 100_000_000i128;
    let sq = |n: i128, k: i128| assert!(n * n <= k * z * z && (n + 1).pow(2) > k * z * z);
    let (s, r, w) = (141421356i128, 223606797i128, 316227766i128);
    sq(s, 2);
    sq(r, 5);
    sq(w, 10);
    let lo = z * z / (w + 1);
    let hi = z * z / w + 1;
    // Packing at radius log c. The line integral is critical here.
    assert!(r > 2 * z && 2 * z + (s + 2) / 2 < 3 * z && r + z / 10 + 1 < 4 * z);
    assert!(2 * z < r && 2 * (2 * z + (s + 2) / 2) < 4 * r);
    assert!(4 * z < 2 * r); // exp(R) below a full member
    assert!(2 * (r + 1) * 3 * (s + 1) < 20 * z * z); // quotient return
    assert!((s + 1) * 2 * z < lo * (4 * r + z)); // stronger than trace averaging alone
    for d in [lo, hi] {
        let den = 11 * z - 2 * d;
        let u = den * 4 * z * 27 * 7 * 11 * 1_000_000;
        let delta = u / z * d;
        let b = u / (2 * den) * 3 * z;
        let logloss = 5 * delta / 4;
        let k = u / (4 * den) * (4 * z - 5 * d);
        let seven = |y: i128| (10 * z - 2 * d) * y / z;
        assert_eq!(3 * u / 2 - seven(b), b);
        assert_eq!(u - k, seven(k) + logloss);
        assert_eq!(logloss * 4 * z, 5 * u * d);
        assert!(seven(k) + 5 * u / 2 > u - k);
        assert!(3 * u / 2 - seven(b + z) < b);
        assert!(174 * b > 25 * u && 14468227 * u < b * z && b * z < 14468230 * u);
        // With no shrink, the sum over repeated identity primes is not bounded by this argument.
        assert!(3 * z > r + 1);
        assert!(2 * u - delta > u && delta < u);
        assert!((3 * z - r) * u < (2 * u - delta) * z);
        let radius_lo = 2 * z * z / (r + 1);
        let radius_hi = 2 * z * z / r + 1;
        assert!(radius_hi < z && 2 * (r + 1) * radius_hi < 4 * z * z + 10 * z);
        assert!(2 * r * (radius_lo + 100) > 4 * z * z);
        for j in 0..=8i128 {
            let scaled = if j == 0 { 2 - 1 - 1 } else { 2 - (1 + j) };
            assert!(scaled <= 0);
        }
        let angular = |cost: i128| {
            let strip = (15 * 7 * u / 9 - 7 * u / 3) / 2 + cost * 7 * u / 9;
            let core = (21 * 17 * u / 27 - 7 * u / 3) / 2 + cost * 17 * u / 27;
            strip.max(core)
        };
        assert_eq!(angular(3), 22 * u / 3);
        assert_eq!(angular(6), 28 * u / 3);
        let cut = 9 * u / 1000;
        let alpha = 163 * u / 1000;
        let eight = |t: i128, m: i128| {
            u - 117 * (b - 33 * t / 25) / 20 - (angular(m) + u) / (u / 9) * t / 9
        };
        for divisor in [100, 22] {
            for t in [0, cut] {
                let y = b - 33 * t / 25;
                assert!(y > 0 && 69 * y * divisor < 1000 * u);
                assert!(7 * t / 9 < y);
                assert_eq!(y + 4 * t / 3, b + t / 75);
                assert!(eight(t, 3) > b + 3 * u / 1000);
                assert!(3 * u / 2 - seven(y) - 25 * t / 3 >= b + 3 * t);
                assert!(2 * u - 10 * y - 58 * t / 9 > b);
            }
            assert!(eight(cut, 6) < b);
            for t in [cut, u / 25] {
                assert!(u / 7 + 2 * t / 9 > b);
            }
            for t in [u / 25, alpha] {
                let y = 3 * u / 22 - 83 * t / 100;
                assert!(y > 0 && 73 * y * divisor < 1000 * u);
                assert!(
                    y + 11 * t / 10 > b
                        && u - 6 * y - 26 * t / 5 > b
                        && 3 * u / 2 - 10 * y - 26 * t / 5 > b
                );
            }
            assert!(u + alpha + 7 * u / divisor < 2 * u - b);
            assert!(8 * alpha / 9 > b && 8 * 81 * u / (9 * 500) < b);
            assert!(u - 4 * alpha > 34 * u / 100 && u - 6 * alpha > 0 && u / 2 - 2 * alpha > 0);
            for v in [
                139 * u / 75,
                18135 * u / 10000,
                1847 * u / 1000,
                1373 * u / 1000,
                885 * u / 1000,
            ] {
                assert!(v < 2 * u - b);
            }
        }
        println!(
            "delta endpoint {d}/{z} near eight margin > {} ppm, short miss margin > {} ppm",
            (eight(cut, 3) - b) * 1_000_000 / u,
            (8 * alpha / 9 - b) * 1_000_000 / u
        );
    }
    println!("0.14468227 < b < 0.14468230; both lists and failure controls pass");
}

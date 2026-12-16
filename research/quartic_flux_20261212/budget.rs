fn main() {
    let z = 1_000_000_000i128;
    let root = |n: i128| {
        let k = (n * z * z).isqrt();
        assert!(k * k < n * z * z && (k + 1) * (k + 1) > n * z * z);
        k
    };
    let (r, s, g) = (root(39), root(2), root(10));
    let c = 3 * z + r; // 3C
    assert!(c * 10 > 3 * 21 * (s + 1)); // C/sqrt(2) > 2.1
    assert!(2 * (s + 1) * (c + 1) < 27 * z * z); // arc separation denominator below 9
    assert!(c + 1 < 3 * g);
    // Test both the suggested interpolated coarse estimate and the exact flux.
    let mix = 9 * (2 * g + 3 * z) + 3 * g;
    assert!(mix > 10 * (c + 1) && mix + 21 < 30 * 312 * z / 100);
    assert!(20 * z + 5 * (s + 1) < 30 * z);
    assert!(root(5) + 1 + z / 10 < 4 * z);
    let m = 21 * z / 10;
    assert!(2 * z < m && 4 * z < 2 * m);
    assert!(2 * (4 * z + s + 1) < 8 * m);
    assert!(m < 3 * z); // unshrunk common-level tail fails
    let (a, b, c_ab) = (7 * 11, 11 * 13, 7 * 11 * 13);
    assert_eq!(a * b, c_ab * 11);
    assert!(a * b > c_ab);
    assert!(c + 1 < 10 * z); // 2*(3C/20)<1
    let lo = (r - 3 * z) / 10;
    let hi = lo + 1;
    for d in [lo, hi] {
        let den = 11 * z - 2 * d;
        let u = den * 4 * z * 7 * 11 * 9 * 100000;
        let delta = u / z * d;
        let b = u / (2 * den) * 3 * z;
        let k = u / (4 * den) * (4 * z - 5 * d);
        let seven = |y: i128| (10 * z - 2 * d) * y / z;
        assert!(delta < u && delta * 21 < 20 * u);
        assert!(m > 2 * z && u - delta > 0);
        assert_eq!(3 * u / 2 - seven(b), b);
        assert_eq!(u - k, seven(k) + 5 * delta / 4);
        assert!(seven(k) + 5 * u / 2 > u - k);
        assert!(3 * u / 2 - seven(b + z) < b);
        // Increasing the leading radius gives more return growth than decay.
        assert!(2 * z - d > 0);
        assert!(d * g > z * z && b * 10000 > 1448 * u);
        assert!(14491352 * u < b * 100000000 && b * 100000000 < 14491354 * u);
        let near = u / 100;
        let alpha = 327 * u / 2000;
        assert!(u / 7 + 2 * u / 1000 < b && 8 * 163 * u / 9000 < b);
        let eight = |t: i128| u - 117 * (b - 33 * t / 25) / 20 - 25 * t / 3;
        assert_eq!((21 * 17 - 7 * 9 + 6 * 17) * u / 54, 22 * u / 3);
        assert!((15 * 7 - 21 + 6 * 7) * u / 18 <= 22 * u / 3);
        for divisor in [22, 100] {
            for t in [0, near] {
                let y = b - 33 * t / 25;
                assert!(y > 7 * t / 9 && 69 * y * divisor < 1000 * u);
                assert_eq!(y + 4 * t / 3, b + t / 75);
                assert!(eight(t) > b + u / 1000);
                assert!(3 * u / 2 - seven(y) - 25 * t / 3 >= b + 3 * t);
                assert!(2 * u - 10 * y - 58 * t / 9 > b);
            }
            for t in [near, u / 25] {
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
            assert!(u - 4 * alpha > 34 * u / 100 && u - 6 * alpha > 0 && u / 2 - 2 * alpha > 0);
            assert!(8 * alpha / 9 > b);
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
            "delta bound {d}/{z} near eight, transition and short margins > {}, {}, {} ppm",
            (eight(near) - b) * 1000000 / u,
            (u / 7 + 2 * near / 9 - b) * 1000000 / u,
            (8 * alpha / 9 - b) * 1000000 / u
        );
    }
    println!("0.14491352 < b < 0.14491354; both lists and controls pass");
}

fn main() {
    let z = 1_000_000_000i128;
    let root = |n: i128| {
        let k = (n * z * z).isqrt();
        assert!(k * k < n * z * z && (k + 1) * (k + 1) > n * z * z);
        k
    };
    let s = root(2);
    let poly = |c: i128| {
        let w = c * (c - 2 * z);
        4 * w * w - 5 * w * z * z - 25 * z.pow(4)
    };
    let c = 3_049_863_657i128;
    assert!(poly(c) < 0 && poly(c + 1) > 0 && 3 * (c + 1) < 3 * z + root(39));
    assert!(3 * (c + 1) < 10 * z);
    // The three original linear supports are minimized relative to distance
    // at a wall or at one of the two crossings, 1/5 and 49/51.
    for (x, y) in [(1i128, 0i128), (5, 1), (51, 49), (1, 1)] {
        let height = (220 * x).max(200 * x + 100 * y).max(151 * (x + y));
        assert!(height * height > 210 * 210 * (x * x + y * y));
    }
    assert!(20 * z + 5 * (s + 1) < 30 * z);
    assert!(root(5) + 1 + z / 10 < 4 * z);
    let m = 21 * z / 10;
    assert!(2 * z < m && 4 * z < 2 * m);
    assert!(2 * (4 * z + s + 1) < 8 * m);
    assert!(m < 3 * z); // unshrunk common-level tail fails
    let (a, b, c_ab) = (7 * 11, 11 * 13, 7 * 11 * 13);
    assert_eq!(a * b, c_ab * 11);
    assert!(a * b > c_ab);
    let lo = z * z / (c + 1);
    let hi = z * z / c + 1;
    // Fourteen preliminary factors and a final dyadic completion.
    assert!(640 * 15 < 10000 - 14 * 15 && 685 * 15 > 10000 + 14 * 15);
    // Padded square-root bounds at the net radius (12/5) log c.
    let line_loss = 2 * z / 11;
    assert!(24 < 2 * 21);
    assert!((2 * z + (s + 1) / 2) * 24 < (3 * z + line_loss) * 21);
    assert!((root(5) + 1 + z / 10) * 24 < 4 * z * 21);
    assert_eq!(12 * 11 - 10 - 110, 12);
    // The principal sum charges c times the gcd range. Check both radii.
    for v in [2_003_000_000i128, 2_024_500_000] {
        let extra = 2 * v - 4 * z;
        let split = 226 * z / 1000;
        let one = z - v * 10 / 21;
        assert!(extra > 0 && 2 * one - 2 > extra);
        assert!(2 * v < 2 * m && (4 * z + s + 1) * v < 8 * m * z);
        assert!(8 * 64 * z / 1000 > extra && v / 4 - 2 * split > extra);
        assert!(12 * split > 55 * extra);
        // Auxiliary prime band exponent 1/10, two reciprocal powers.
        assert!(z / 5 > extra && v / 4 - z / 5 > extra);
        assert!(lo * v * 14502 > (11 * 14502 - 150000) * z * z);
        if v > 201 * z / 100 {
            assert!(one < extra && (m - 2 * z) * 64 < 1000 * extra);
            // At 2.026 the two demands on the split are incompatible.
            let larger = 2026 * z / 1000;
            let e = 2 * larger - 4 * z;
            assert!(2 * 55 * e > 12 * (larger / 4 - e));
        }
        println!(
            "radius {v}/{z} extra {extra}/{z}, scaled tail slack {} ppm",
            (12 * split - 55 * extra) / 55000
        );
    }
    assert!(8 * (c + 1) < 25 * z);
    for d in [lo, hi] {
        let gain = if d == lo {
            4049 * d / 2000
        } else {
            4049 * d / 2000 + 1
        };
        let den = 11 * z - gain;
        let u = den * 4 * z * 7 * 11 * 9 * 100000;
        let delta = u / z * d;
        let b = u / (2 * den) * 3 * z;
        let k = u / den * z;
        let seven = |y: i128| (10 * z - gain) * y / z;
        assert!(delta < u && delta * 21 < 20 * u && 4 * delta < 3 * u);
        assert_eq!(3 * u / 2 - seven(b), b);
        assert_eq!(u - k, seven(k));
        assert!(seven(k) + 5 * delta / 4 > u - k);
        assert!(14512103 * u < b * 100000000 && b * 100000000 < 14512104 * u);
        assert!(90325264 * u < (u - k) * 100000000 && (u - k) * 100000000 < 90325265 * u);
        let near = 21 * u / 2000;
        let alpha = 327 * u / 2000;
        assert!(u / 7 + 2 * u / 900 < b && 8 * 163 * u / 9000 < b && 69 * b > 10 * u);
        let eight = |t: i128| u - 146 * (b - 33 * t / 25) / 25 - 25 * t / 3;
        assert_eq!((21 * 17 - 7 * 9 + 6 * 17) * u / 54, 22 * u / 3);
        assert!((15 * 7 - 21 + 6 * 7) * u / 18 <= 22 * u / 3);
        for divisor in [22, 100] {
            for t in [0, near] {
                let y = b - 33 * t / 25;
                assert!(y > 7 * t / 9 && 685 * y * divisor < 10000 * u);
                assert_eq!(y + 4 * t / 3, b + t / 75);
                assert!(eight(t) > b + u / 2000);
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
    println!("0.14512103 < b < 0.14512104; both lists and controls pass");
}

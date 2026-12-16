fn gaps() {
    let mut orders = 0;
    let mut critical = 0;
    for mut n in 0..256 {
        let mut m = 0usize;
        let mut seq = vec![];
        for _ in 0..4 {
            let k = n % 4;
            n /= 4;
            if m & (1 << k) != 0 {
                break;
            }
            m |= 1 << k;
            seq.push(m);
        }
        if seq.len() != 4 {
            continue;
        }
        orders += 1;
        for (i, &mask) in seq[..3].iter().enumerate() {
            let mut pair = 0i64;
            let mut end = 0;
            for l in 0..4 {
                for r in l + 1..=4 {
                    let s = (1 << r) - (1 << l);
                    if s & mask == s {
                        if l == 0 || r == 4 {
                            end += 1;
                        } else {
                            pair += 1;
                        }
                    }
                }
            }
            let v = i as i64 + 1 + pair;
            let twice_h = 2 * pair + end;
            if 3 * v == 2 * twice_h {
                assert_eq!(i, 2);
                assert!(mask == 7 || mask == 14);
                assert_eq!(29 * twice_h - 40 * v, 21);
                critical += 1;
            } else {
                assert!(40 * v > 29 * twice_h);
            }
        }
    }
    assert_eq!((orders, critical), (24, 12));
    println!("gap orders={orders} critical endpoint orders={critical}");
}
fn main() {
    gaps();
    let a = 1_414_213i128;
    let c = 2_236_067i128;
    let z = 1_000_000i128;
    assert!(a * a < 2 * z * z && (a + 1).pow(2) > 2 * z * z);
    assert!(c * c < 5 * z * z && (c + 1).pow(2) > 5 * z * z);
    assert!(10000 * a > 2584 * (z + 2 * c + 2) && 10000 * (a + 1) < 2585 * (z + 2 * c));
    for n in [2584i128, 2585] {
        let d = 110000 - 2 * n;
        let u = 2 * d * 7 * 11 * 27 * 1000000;
        let b = u / (2 * d) * 30000;
        let kappa = u / d * (10000 - 2 * n);
        let h = u / 7;
        let s = 9 * (b - h) / 11;
        let g = b - s;
        let t = 9 * kappa / 11;
        assert_eq!(11 * (g - h), 2 * (b - h));
        assert_eq!(g, h + 2 * s / 9);
        assert_eq!(u - kappa + t, u - 2 * t / 9);
        assert!(h + (b - h) / 11 < g && g < b && s < u / 25);
        assert!(142898 * u < g * 1000000 && g * 1000000 < 142900 * u);
        assert!(b - s - 1 < g && h + 2 * (s - 1) / 9 < g);
        let (mean, strip, core) = (7 * u / 3, 7 * u / 9, 17 * u / 27);
        assert_eq!(3 * strip, mean);
        assert_eq!(2 * u + 3 * core - 2 * strip, mean);
        assert!(5 * core > mean && 6 * core > 5 * core && 2 * core < mean && 4 * core > mean);
        let cost = 49 * u / 9;
        let extra = 28 * u / 3;
        for (degree, width) in [(15, strip), (21, core)] {
            let q = (degree * width - mean) / 2;
            assert!(q <= cost && q + 6 * width <= extra);
        }
        assert_eq!(mean + cost, 7 * (10 * u / 9));
        for v in [0, u / 25] {
            let y = h - 10 * v / 9;
            assert!(y > 0 && 69 * y < 10 * u);
            let target = h + 2 * v / 9;
            assert_eq!(y + 4 * v / 3, target);
            assert_eq!(u - 6 * y - 58 * v / 9, target);
            assert_eq!(3 * u / 2 - 19 * y / 2 - 31 * v / 3, target);
            assert!(2 * u - 10 * y - 58 * v / 9 > target);
        }
        let alpha = 81 * u / 500;
        for x in [u / 25, alpha] {
            let y = 3 * u / 22 - 21 * x / 25;
            assert!(y > 0 && 73 * y < 10 * u);
            assert!(
                y + 11 * x / 10 > g
                    && u - 6 * y - 26 * x / 5 > g
                    && 3 * u / 2 - 10 * y - 26 * x / 5 > g
            );
        }
        let (eta, low, mid, r, k) = (
            u / 1000,
            86 * u / 100,
            84 * u / 100,
            6 * u / 100,
            2 * u / 100,
        );
        assert!(2 * k < r && 12 * eta < u && eta < u / 100);
        assert!(u + low + 7 * eta > 2 * u - g);
        for x in [
            3 * u - 4 * low / 3,
            3 * u - 29 * mid / 20 + 21 * r / 40,
            5 * u / 2 - 277 * mid / 250,
            2 * u - mid / 2,
            3 * u / 2,
            u + mid + 7 * eta,
            u + low + 7 * eta - k,
            u / 2 + low + 13 * eta,
            low + 25 * eta,
            2 * u - 8 * alpha / 9,
            u + 7 * u / 100 + alpha,
            u + 7 * u / 22 + alpha,
        ] {
            assert!(x < 2 * u - g);
        }
    }
    println!("mean=7/3 costs=49/9,28/3 slopes=2/9,2/9,2/9");
    println!("class exponent between 0.142898 and 0.142900; both lists pass");
}

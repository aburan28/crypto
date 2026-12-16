fn gcd(a: i64, b: i64) -> i64 {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}
fn lifts(q: i64, r: i64, u: i64, units: bool) -> usize {
    let d = gcd(q, r);
    let m = q * r / d;
    let mut count = 0;
    for x in 0..q {
        if units && gcd(q, x) != 1 {
            continue;
        }
        for y in 0..r {
            if units && gcd(r, y) != 1 {
                continue;
            }
            if (x * (r / d) - y * (q / d) - u).rem_euclid(m) == 0 {
                count += 1
            }
        }
    }
    assert!(count <= d as usize);
    if !units {
        assert_eq!(count, d as usize)
    }
    count
}
fn main() {
    for (q, r, cap) in [
        (35, 35, 400),
        (35, 39, 400),
        (143, 187, 1900),
        (143, 143, 1900),
    ] {
        let d = gcd(q, r);
        let m = q * r / d;
        assert!(q * 20 >= cap && q * 10 <= cap && r * 20 >= cap && r * 10 <= cap);
        let mut triples = 0;
        let mut bound = 0;
        let t = m / (3 * cap);
        let s = m / cap;
        for w in -s..=s {
            let z = lifts(q, r, w, true);
            if z == 0 {
                continue;
            }
            assert_eq!(w == 0, q == r);
            for v in -t..=t {
                let y = lifts(q, r, v, false);
                for u in -t..=t {
                    // a=1,b=0, determinant budget 1/3+1/3+1/9.
                    let det = (u + v) * w - v * v;
                    assert!(det.abs() < m / d);
                    if det % (m / d) != 0 {
                        continue;
                    }
                    assert_eq!(det, 0);
                    if q == r {
                        assert_eq!((u, v, w), (0, 0, 0))
                    }
                    triples += 1;
                    bound += y * z;
                }
            }
        }
        assert!(triples > 0);
        if q == r {
            assert_eq!(triples, 1);
            assert!(bound <= q as usize * q as usize)
        } else {
            // With y=0 and b=qr, both cone first coordinates can vanish.
            assert!(lifts(q, r, 1, true) > 0);
            let b = q * r;
            assert_eq!(b % (m / d), 0);
            assert!(b > 1);
        }
        println!("q={q} r={r} gcd={d} triples={triples} lift bound={bound}");
    }
    for k in 2..=5u32 {
        let scale = 8u128.pow(k);
        let m = scale * scale;
        let cap = m * scale;
        let pairs = m * cap.pow(2);
        assert_eq!(pairs / m, cap.pow(2));
        assert!(scale > 7u128.pow(k));
    }
    let mut rejected = 0;
    for k in [15u128, 2001] {
        let l = 1_000_000;
        let ell = 14;
        assert!(5 * ell * k * 3 < l);
        rejected += 1;
    }
    println!("{rejected} fixed-count failures at synthetic log parameters");
}

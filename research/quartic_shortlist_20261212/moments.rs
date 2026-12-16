fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}
fn product(ps: &[i128], mask: usize) -> i128 {
    ps.iter()
        .enumerate()
        .filter(|(i, _)| mask >> i & 1 == 1)
        .map(|(_, p)| p)
        .product()
}
fn main() {
    let ps = [17, 19, 23, 29, 31, 37, 41, 43];
    let aux = [3, 5, 7];
    for k in 2..=6 {
        let mut rows = Vec::new();
        let mut retained = [0i128; 256];
        let mut mass = 0;
        let mut diag = 0;
        let mut dev = 0;
        for c in 0usize..256 {
            if c.count_ones() != k {
                continue;
            }
            for d in 0usize..8 {
                let m = product(&ps, c) * product(&aux, d);
                let w = 8 >> d.count_ones();
                mass += w;
                diag += w * w * (1 << d.count_ones());
                let s = product(&[-5, 0, 1], d);
                dev += w * (s - 1).abs();
                let mut check = 0;
                for (i, r) in retained.iter_mut().enumerate() {
                    if i & c != i {
                        continue;
                    }
                    let x = product(&[42, 35, 6, 1, 0, 0, 0, 0], i);
                    let term = x * product(&[-41, -34, -5, 0, 1, 1, 1, 1], c ^ i);
                    *r += term * w * s;
                    check += term;
                }
                assert_eq!(check, 1);
                rows.push((m, w, s));
            }
        }
        assert_eq!(diag, 8 * mass);
        let sum: i128 = rows.iter().map(|(_, w, s)| w * s).sum();
        assert_eq!(sum, retained.iter().sum());
        assert!((mass - sum).abs() <= dev);
        assert!(sum * sum <= 16 * retained.iter().map(|v| v * v).sum::<i128>());
        let mut first = 0;
        let mut half_upper = 0;
        let mut expansion = 0;
        for &(m, w, _) in &rows {
            expansion +=
                w * ((if m % 3 == 0 { 7 } else { 1 }) * (if m % 5 == 0 { 2 } else { 1 }) - 1);
            for &(n, v, _) in &rows {
                let h = gcd(m, n);
                first += h * w * v;
                let mut lo = 0;
                let mut hi = h + 1;
                while hi - lo > 1 {
                    let mid = (lo + hi) / 2;
                    if mid * mid >= h {
                        hi = mid
                    } else {
                        lo = mid
                    }
                }
                half_upper += hi * w * v;
            }
        }
        assert!(half_upper * half_upper <= 2 * mass * mass * first);
        assert!(dev <= expansion);
        println!("k={k} rows={} mass={mass} diagonal units={diag} first numerator={first} ceil-root numerator={half_upper}",rows.len());
    }
    let mut signed = 0;
    for i in 1usize..256 {
        let h = product(&ps, i);
        let mut count = 0;
        let mut tot = 0;
        for a in 0..=i {
            if a & i != a {
                continue;
            }
            let x = product(&ps, a);
            let y = h / x;
            assert_eq!(gcd(x, y), 1);
            count += 1;
            for b in 0..=i {
                if b & i == b {
                    tot += h * product(&ps, a & b) / product(&ps, a | b);
                }
            }
        }
        assert_eq!(tot, count * product(&ps.map(|q| q + 1), i));
        assert_eq!(count, 1 << i.count_ones());
        assert!(count * count * count * count <= h);
        signed += count;
    }
    println!("{signed} signed splits and 255 shared-level identities");
    for k in 1u32..=40 {
        let h = 1u128 << (k * 3);
        assert!(5u128.pow(k) < h);
        assert!(7u128.pow(k) < h);
    }
}

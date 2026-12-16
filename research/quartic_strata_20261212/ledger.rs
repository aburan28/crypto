use std::ops::{Add, Div, Mul, Sub};
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Q(i128, i128);
fn q(a: i128, b: i128) -> Q {
    assert!(b > 0);
    let (mut x, mut y) = (a.abs(), b);
    while y > 0 {
        (x, y) = (y, x % y)
    }
    Q(a / x, b / x)
}
fn n(a: i128) -> Q {
    q(a, 1)
}
impl PartialOrd for Q {
    fn partial_cmp(&self, b: &Q) -> Option<std::cmp::Ordering> {
        fn compare(x: Q, y: Q) -> std::cmp::Ordering {
            let a = x.0.div_euclid(x.1);
            let b = y.0.div_euclid(y.1);
            let m = x.0.rem_euclid(x.1);
            let n = y.0.rem_euclid(y.1);
            if a != b {
                return a.cmp(&b);
            }
            if m == 0 || n == 0 {
                return m.cmp(&n);
            }
            compare(Q(y.1, n), Q(x.1, m))
        }
        Some(compare(*self, *b))
    }
}
impl Add for Q {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        let ratio = q(self.1, b.1);
        q(self.0 * ratio.1 + b.0 * ratio.0, self.1 * ratio.1)
    }
}
impl Sub for Q {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        self + Q(-b.0, b.1)
    }
}
impl Mul for Q {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let x = q(self.0, b.1);
        let y = q(b.0, self.1);
        q(x.0 * y.0, x.1 * y.1)
    }
}
impl Div for Q {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        self * q(b.1, b.0)
    }
}
impl Q {
    fn ppm(self) -> i128 {
        (self.0 * 1_000_000).div_euclid(self.1)
    }
}
fn main() {
    let v = q(2628930, 1000000);
    let c = q(3049864, 1000000);
    let delta = q(327884, 1000000);
    let lambda = q(3, 2);
    assert!(lambda * delta < n(1) && delta < n(2) / v);
    let a = q(21, 10);
    let s = q(1414213, 1000000);
    let t = q(2236068, 1000000);
    assert!(s * s < n(2) && t * t > n(5));
    let plane = (n(2) + n(1) / s) / a;
    let flag = (t + q(1, 10)) / a;

    let u0 = q(10, 87);
    let loss = n(2) * u0;
    let ranks = [
        q(19, 2),
        n(6) + plane * v,
        n(6) + flag * v,
        q(442, 100) + n(2) * v,
    ];
    let eight = [
        n(4) + plane * q(41, 100) * c,
        n(3) + q(11, 5) * q(41, 100) * c,
    ];
    for x in ranks {
        assert!(x + loss < n(10) - q(14, 10000))
    }
    for x in eight {
        assert!(x + loss < n(6))
    }
    assert!(lambda * (n(2) / v - delta) > q(1, 2));
    assert!(lambda * delta < q(1, 2));
    assert!(n(2) + lambda * delta - lambda * n(2) < n(0));
    assert!(n(2) + lambda * delta - lambda * (q(463, 274) + n(1) / v) < n(0));
    println!(
        "other rank margins ppm {:?} {:?}",
        ranks.map(|r| (n(10) - r - loss).ppm()),
        eight.map(|r| (n(6) - r - loss).ppm())
    );
    let rate = q(463, 274);
    let ext = q(100, 151) * v;
    assert!(ext < q(1742, 1000));
    let p = q(204, 1000);
    let thin = q(17, 100);
    for u in [q(1, 10), u0] {
        let old = n(5) + n(2) * v - (n(2) + u) * p + n(2) * u;
        let gain = n(4) + n(1) - u + u * (ext + q(4, 10));
        let full = n(4) + ext / n(2) + n(2) * u;
        let large = [
            gain + n(2) * v - (n(2) + u) * p,
            gain + rate * v + (n(2) - u) * p,
            full + n(2) * v - (n(2) + u) * p,
            full + rate * v + (n(2) - u) * p,
            old + (n(2) + u) * (p - thin) - q(8, 10),
            n(5) + n(2) * u + rate * v + (n(2) - u) * thin,
        ];
        assert!(n(2) + u + lambda * delta - lambda * (rate + (n(1) - u) / v) < n(0));
        assert!(n(2) + lambda * delta - lambda * rate < n(0));
        for r in large {
            assert!(r < n(10))
        }
        if u == u0 {
            assert!(old > n(10));
            assert!(old + (n(2) + u) * (p - thin) > n(10));
            assert!(n(2) + q(5, 4) * q(327883, 1000000) - q(5, 4) * rate > n(0));
        }
        println!(
            "higher rank margins ppm at {u:?} {:?}",
            large.map(|r| (n(10) - r).ppm())
        );
    }
    let start = q(1, 10);
    let pair = q(10885, 100000);
    let broad = q(5, 1000);
    let long = q(132, 1000);
    let eta = n(3) * (pair + broad);
    let xi = n(6) * pair + broad;
    assert_eq!(n(2) * xi + eta, n(15) * pair + n(5) * broad);
    let theta = |u: Q| q(1961, 10000) + u * q(1, 10);
    let global = q(36, 100);
    let near = q(182, 10000);
    let mid = q(1, 25);
    let cap = q(16665, 100000);
    let cut = q(21, 25);
    let end = q(862, 1000);
    let intercept = q(147958, 1000000);
    let slope = q(1344, 10000);
    let tilt = q(1478, 100000);
    let mesh = |u: Q| q(18530, 100000) + q(133, 1000) * u;
    let scale = |u: Q| n(3) / (n(3) - u);
    let loss = |u: Q| n(2) * u / (n(3) - u);
    let box_power = |u: Q, w: Q| w * (n(1) + loss(u) / n(2)) - loss(u);
    let deep = q(2298, 10000);
    let width = q(46, 10000);
    let j = q(77, 1000);
    let strip = q(108, 1000);
    let haar = n(3) * strip + n(9) * width;
    let dim = n(6) * strip - n(3) * width;
    assert_eq!(dim, (n(15) * strip + n(3) * width - haar) / n(2));
    let core = q(366, 1000);
    let cd = (n(21) * j - core) / n(2);
    assert!(n(2) * mesh(q(1, 10)) > core);
    assert!(n(2) * mesh(q(1, 10)) - n(2) * strip + n(3) * j + width > core);
    assert!(n(5) * j + n(8) * width > core);
    assert!(n(11) * (j - width / n(2)) > core);
    assert!(strip > j && j > width / n(2));
    assert!(n(1) - n(4) * deep > q(8, 100));
    assert!((n(1) - q(4, 9) * mesh(q(1, 10))) * scale(u0) < n(1));
    assert!(scale(u0) - n(1) < q(1, 2) - n(2) * deep);
    assert!(q(133, 1000) * (n(1) + loss(u0) / n(2)) + slope < q(2, 3) * (n(1) - deep / n(2)));
    assert!(mesh(start) - n(8) * broad > long && long > pair && pair > broad);
    assert!(mesh(u0) < theta(start) && theta(u0) < deep);
    assert!(n(2) * mesh(start) > global);
    assert!(n(2) * mesh(start) - n(2) * pair + n(3) * j > global);
    assert!(n(5) * j > global && n(11) * j > global && pair > j);
    let isolated = |u: Q| {
        let k = mesh(u) - width / n(2);
        k - loss(u) * (n(1) - k + n(4) * broad)
    };
    assert!(q(133, 1000) * (n(1) + loss(u0)) + slope < q(2, 3) * (n(1) - deep));
    for z in [q(861982568, 1000000000), q(861982569, 1000000000)] {
        let h = n(11) - z;
        let b = q(3, 2) / h;
        let d = b * (n(1) - n(1) / h);
        assert!(b < intercept && d / (n(1) - start / h) > slope && b / (h - u0) < tilt);
        let beta = |u: Q| q(3, 2) / (h - u);
        let target = |u: Q| beta(u) * (n(1) - u);
        for u in [q(1, 10), q(1, 9), u0] {
            let r = scale(u);
            assert_eq!(r * (n(1) - u), n(1) - loss(u));
            assert_eq!(n(3) - n(2) * r, n(1) - loss(u));
            for j in [r - q(1, 10000), r + q(1, 10000)] {
                assert!(j * (n(1) - u) < n(1) - loss(u) || n(3) - n(2) * j < n(1) - loss(u));
            }
            let bound = intercept - slope * u;
            let largest = intercept + tilt * u;
            let actual = target(u);
            assert!(actual <= bound && largest >= beta(u));
            assert_eq!(actual, b - d * u / (n(1) - u / h));
            assert_eq!(actual, q(3, 2) - (n(10) - z) * beta(u));
            let bump = q(1, 100000);
            assert!((beta(u) - bump) * (n(1) - u) < actual);
            assert!(q(3, 2) - (n(10) - z) * (beta(u) + bump) < actual);
            let check = |x: Q| {
                assert!(x > bound);
                (x - bound).ppm()
            };
            let mut gaps = Vec::new();
            for t in [n(0), near] {
                let y = largest - q(4, 3) * t;
                assert!(b - q(4, 3) * t > q(7, 9) * t);
                assert!(q(4, 3) * (n(10) - z) > q(25, 3));
                gaps.push(check(
                    n(1) - q(559, 100) * y
                        - u * (intercept + tilt * u0 - q(4, 3) * t)
                        - q(25, 3) * t,
                ));
                gaps.push(check(n(2) - n(10) * y - q(58, 9) * t));
            }
            for t in [near, mid] {
                let y = q(1, 7) - q(10, 9) * t;
                assert!(y > q(7, 9) * t);
                let bridge = q(1, 7) + q(2, 9) * t - u * y;
                assert_eq!(bridge, y * (n(1) - u) + q(4, 3) * t);
                assert_eq!(bridge, n(1) - (n(6) + u) * y - q(58, 9) * t);
                gaps.push(check(bridge));
                gaps.push(check(q(3, 2) - q(19, 2) * y - q(31, 3) * t));
                gaps.push(check(n(2) - n(10) * y - q(58, 9) * t));
            }
            for (t, r) in [(mid, mid), (cap, cap), (mesh(u), cap)] {
                let y = (n(1) - n(6) * r) / n(7);
                assert!(y >= q(1, 70000));
                let sav = (n(1) - u) * y + n(2) * r - t;
                assert_eq!(sav, n(1) - (n(6) + u) * y - n(4) * r - t);
                gaps.push(check(sav));
                gaps.push(check(q(3, 2) - n(10) * y - n(4) * r - t));
            }
            assert!(mesh(u) < deep);
            for (mass, cost) in [(haar, dim), (core, cd)] {
                let y = (n(1) - mass - cost) / n(7);
                assert!(y >= q(1, 70000));
                let cl = mass + (n(1) - u) * y - deep;
                assert_eq!(cl, n(1) - (n(6) + u) * y - deep - cost);
                gaps.push(check(cl));
                gaps.push(check(q(3, 2) - n(10) * y - deep - cost));
            }
            for (mass, cost) in [
                (eta, xi),
                (n(3) * long, n(4) * long),
                (global, (n(21) * j - global) / n(2)),
            ] {
                let y = (n(1) - mass - cost) / n(7);
                assert!(y >= q(1, 70000));
                let saving = mass + (n(1) - u) * y - theta(u);
                assert_eq!(saving, n(1) - cost - (n(6) + u) * y - theta(u));
                gaps.push(check(saving));
                gaps.push(check(q(3, 2) - cost - n(10) * y - theta(u)));
            }
            let cl = box_power(u, q(8, 9) * deep);
            let m = box_power(u, theta(u) - width / n(2));
            gaps.extend([check(isolated(u)), check(m), check(cl)]);
            if u == q(1, 9) {
                assert!(box_power(u, mesh(u)) < actual);
                assert!(n(3) * pair + (n(1) - u) * (n(1) - n(9) * pair) / n(7) - theta(u) < actual);
            }
            if u == u0 {
                let y = beta(u) - q(4, 3) * near;
                assert!(n(1) - (q(28, 5) + u) * y - q(25, 3) * near < actual);
                let eight = q(1, 8);
                assert!(box_power(eight, q(8, 9) * deep) < target(eight));
                assert!(scale(eight) - n(1) > q(1, 2) - n(2) * deep);
                println!(
                    "g=8 deep deficit={} ppm, coarse width deficit={} ppm",
                    (target(eight) - box_power(eight, q(8, 9) * deep)).ppm(),
                    (scale(eight) - n(1) - q(1, 2) + n(2) * deep).ppm()
                );
            }
            println!(
                "isolated, intermediate, deep margins over affine bound in ppm {:?}",
                [isolated(u), m, cl].map(check)
            );
            for cost in [
                n(1) + mesh(u) + q(7, 1000),
                n(3) - q(4, 3) * end,
                q(5, 2) - q(277, 250) * cut,
                n(2) - cut / n(2),
                q(3, 2),
                n(1) + cut + q(7, 1000),
                n(3) - q(29, 20) * cut + q(21, 40) * q(3, 50),
                n(1) + end + q(7, 1000) - q(1, 50),
                q(1, 2) + end + q(13, 1000),
                end + q(25, 1000),
            ] {
                gaps.push(check(n(2) - cost));
            }
            println!("z={z:?} u={u:?} first order={} ppm target={} ppm smallest strict gap={} ppm deep gap={} ppm",d.ppm(),actual.ppm(),gaps.iter().min().unwrap(),(cl-actual).ppm());
        }
    }
    println!("strip mean={haar:?} cost={dim:?}, core mean={core:?} cost={cd:?}, pair mean={eta:?} cost={xi:?}");
}

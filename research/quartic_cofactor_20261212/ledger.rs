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

    let u0 = q(1, 10);
    let loss = n(2) * u0;
    let ranks = [
        q(19, 2),
        n(6) + plane * v,
        n(6) + flag * v,
        q(442, 100) + n(2) * v,
    ];
    let eight = [n(4) + plane * q(2, 5) * c, n(3) + q(11, 5) * q(2, 5) * c];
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
    for u in [q(1, 12), u0] {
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
    let near = q(1855, 100000);
    let mid = q(1, 25);
    let cap = q(16665, 100000);
    let cut = q(21, 25);
    let end = q(862, 1000);
    let intercept = q(147958, 1000000);
    let slope = q(1344, 10000);
    let tilt = q(1475, 100000);
    let mesh = |u: Q| q(18530, 100000) + q(133, 1000) * u;
    let scale = |u: Q| n(3) / (n(3) - u);
    let loss = |u: Q| n(2) * u / (n(3) - u);
    let box_power = |u: Q, w: Q| w * (n(1) + loss(u) / n(2)) - loss(u);
    let deep = q(2214, 10000);
    let width = q(36, 10000);
    let j = q(77, 1000);
    let strip = q(10865, 100000);
    let haar = n(3) * strip + n(9) * width;
    let dim = n(6) * strip - n(3) * width;
    assert_eq!(dim, (n(15) * strip + n(3) * width - haar) / n(2));
    let core = q(36, 100);
    let cd = (n(21) * j - core) / n(2);
    assert!(n(2) * mesh(n(0)) > core);
    assert!(n(2) * mesh(n(0)) - n(2) * strip + n(3) * j + width > core);
    assert!(n(5) * j + n(8) * width > core);
    assert!(n(11) * (j - width / n(2)) > core);
    assert!(strip > j && j > width / n(2));
    assert!(n(1) - n(4) * deep > q(11, 100));
    assert!((n(1) - q(4, 9) * mesh(n(0))) * scale(u0) < n(1));
    assert!(scale(u0) - n(1) < q(1, 2) - n(2) * deep);
    assert!(q(133, 1000) * (n(1) + loss(u0) / n(2)) + slope < q(2, 3) * (n(1) - deep / n(2)));
    for z in [q(861982568, 1000000000), q(861982569, 1000000000)] {
        let h = n(11) - z;
        let b = q(3, 2) / h;
        let d = b * (n(1) - n(1) / h);
        assert!(b < intercept && d / (n(1) - q(1, 12) / h) > slope && b / (h - u0) < tilt);
        let beta = |u: Q| q(3, 2) / (h - u);
        let target = |u: Q| beta(u) * (n(1) - u);
        for u in [q(1, 12), q(1, 11), u0] {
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
                    n(1) - q(28, 5) * y - u * (intercept + tilt * u0 - q(4, 3) * t) - q(25, 3) * t,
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
            let old_width = q(9, 1000);
            let old_deep = q(217, 1000);
            if u == q(1, 11) {
                gaps.push(check(box_power(u, q(8, 9) * old_deep)));
                gaps.push(check(box_power(u, mesh(u) - old_width / n(2))));
                let m = n(3) * q(95, 1000) + n(9) * old_width;
                let c = n(6) * q(95, 1000) - n(3) * old_width;
                gaps.push(check(m + (n(1) - u) * (n(1) - m - c) / n(7) - old_deep));
            }
            if u == u0 {
                assert!(box_power(u, q(8, 9) * old_deep) < actual);
                assert!(box_power(u, mesh(u) - old_width / n(2)) < actual);
                let old_cost = (n(21) * strip - haar) / n(2);
                assert!(old_cost + haar > n(1));
            }
            assert!(box_power(q(1, 9), mesh(q(1, 9))) < target(q(1, 9)));
            let cl = box_power(u, q(8, 9) * deep);
            gaps.push(check(box_power(u, q(8, 9) * deep)));
            gaps.push(check(box_power(u, mesh(u) - width / n(2))));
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
    println!("strip mean={haar:?} cost={dim:?}, core mean={core:?} cost={cd:?}, rejected unchanged mesh at 10 and 9");
}

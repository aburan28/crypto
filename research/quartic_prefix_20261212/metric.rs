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
        (self.0 * b.1).partial_cmp(&(b.0 * self.1))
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
    let a = q(233, 100);
    let b = q(48, 100);
    let ratio = (n(1) - b) / (a - n(2) * b);
    assert_eq!(ratio, q(52, 137));
    let d = q(1, 4) / (a - n(2) * b);
    let c = q(3, 4) - b * d;
    assert!(c > n(0) && d > n(0));
    assert_eq!(n(2) * c + a * d, q(7, 4));
    assert_eq!(c + b * d, q(3, 4));
    let r = n(2) * (c + d);
    assert_eq!(r, q(3, 2) + q(26, 137));
    let mut equal = 0;
    for x in 1..=400i128 {
        for y in 0..=x {
            let f = (200 * x + 100 * y).max(233 * x + 48 * y);
            let lhs = (7 * x + 3 * y) * 50 * r.1;
            let rhs = r.0 * f;
            assert!(lhs <= rhs);
            if lhs == rhs {
                assert!(x * 33 == y * 52);
                equal += 1;
            }
        }
    }
    assert!(equal > 0);
    let lo = q(30498636578, 10000000000);
    let hi = q(30498636580, 10000000000);
    for (m, lower) in [(lo, true), (hi, false)] {
        let val = n(8) * (m - n(1)) * (m - n(1)) - n(13);
        assert!(val > n(0));
        // Compare without squaring a forty-digit denominator.
        let root = if lower {
            q(41231056256, 10000000000)
        } else {
            q(41231056257, 10000000000)
        };
        assert_eq!(root * root < n(17), lower);
        assert_eq!(val < n(5) * root, lower);
    }
    let vl = q(2628929308, 1000000000);
    let vh = q(2628929310, 1000000000);
    assert!(lo * q(861982568269305, 1000000000000000) > vl);
    assert!(hi * q(861982568269310, 1000000000000000) < vh);
    for v in [vl, vh] {
        let prefix = (n(2) - r) * v / n(4);
        let threshold = (n(2) - prefix) / (n(5) - n(2) * v + n(2) * prefix);
        assert!(prefix < q(21, 100));
        assert!(threshold > q(1198102, 100000) && threshold < q(1198103, 100000));
        let u = n(1) / threshold;
        let one = |a: Q| n(5) + n(2) * v - (n(2) + u) * a + n(2) * u;
        let two = |a: Q| n(5) + r * v + (n(2) - u) * a + n(2) * u;
        assert_eq!(one(prefix), n(10));
        assert_eq!(two(prefix), n(10));
        assert!(one(prefix - q(1, 100000)) > n(10));
        assert!(two(prefix + q(1, 100000)) > n(10));
        let margin = |g: i128, rate: Q, sparse: bool| {
            let t = (n(2) - rate) * v / n(4);
            n(5) - n(2) * v + n(2) * t - (n(2) - if sparse { t } else { n(0) }) / n(g)
        };
        let old = q(17, 10);
        assert!(margin(14, old, false) < n(0) && margin(14, old, true) > n(0));
        assert!(margin(13, old, true) < n(0));
        assert!(margin(12, r, true) > n(0) && margin(12, r, false) < n(0));
        assert!(margin(11, r, true) < n(0));
        println!("v={v:?} rate={r:?} crossing ppm={} prefix ppm={} margins ppm old dense 14={}, old sparse 14={}, old sparse 13={}, new sparse 12={}, new sparse 11={}",threshold.ppm(),prefix.ppm(),margin(14,old,false).ppm(),margin(14,old,true).ppm(),margin(13,old,true).ppm(),margin(12,r,true).ppm(),margin(11,r,true).ppm());
    }
    println!("{equal} equality rays on relaxed chamber grid");
}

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
    let v = q(2628930, 1000000);
    let c = q(3049864, 1000000);
    let delta = q(327884, 1000000);
    let lambda = q(5, 4);
    assert!(lambda * delta < n(1) && delta < n(2) / v);
    let a = q(21, 10);
    let s = q(1414213, 1000000);
    let t = q(2236068, 1000000);
    assert!(s * s < n(2) && t * t > n(5));
    let plane = (n(2) + n(1) / s) / a;
    let flag = (t + q(1, 10)) / a;
    let aux = q(1, 1000);
    let loss = n(10) * aux;
    assert!(q(1, 100000) * n(2) < aux / n(2));
    assert!(lambda * (n(2) / v - delta) > q(1, 2));
    assert!(n(2).0.pow(4) < 17);
    assert!(n(6) + loss + lambda * delta < n(10));
    assert!(n(4) + loss + plane * q(2, 5) * c < n(6));
    assert!(n(3) + loss + q(11, 5) * q(2, 5) * c < n(6));
    let rank = [
        q(19, 2),
        n(6) + plane * v,
        n(6) + flag * v,
        q(442, 100) + n(2) * v,
        n(5) + n(2) * v - q(380, 1000),
        n(5) + q(17, 10) * v + q(420, 1000),
    ];
    for r in rank {
        assert!(r + loss < n(10) - q(100, 1000))
    }
    for rate in [n(2), q(17, 10) + n(1) / v] {
        assert!(n(2) + lambda * delta - lambda * rate < n(0));
    }
    assert!(q(7, 2) / v > delta && n(1) > delta);
    assert!(n(4) + plane * q(2, 5) * c < n(6));
    assert!(n(3) + q(11, 5) * q(2, 5) * c < n(6));
    println!(
        "rank margins after auxiliary loss in ppm {:?}",
        rank.map(|r| (n(10) - r - loss).ppm())
    );
    // A prefix of radical exponents reaches .19 unless W has exponent < .38.
    let mut prefix = 0;
    for k in 55..=500 {
        let target = 19 * k;
        assert!(110 <= 2 * k);
        assert!(3 * 110 < target);
        for j in 0..target {
            for step in [90, 100, 110] {
                if j + step >= target {
                    assert!(j + step <= 21 * k);
                    prefix += 1;
                }
            }
        }
    }
    println!("{prefix} prefix crossings, any three too small throughout");
    // Tail of fractional divisor moment with h^theta, theta<=1/2,
    // over [2^(2i),2^(2i+2)) is bounded by 4*2^-i.
    assert!(lambda * delta < q(1, 2));
    let sum = (0..=60).fold(n(0), |s, i| s + q(4, 1i128 << i));
    assert!(sum < n(8));
    let near = q(47, 2000);
    let mid = q(1, 25);
    let small = q(16656, 100000);
    let cut = q(21, 25);
    let end = q(862, 1000);
    assert!(n(1) - n(6) * small == q(64, 100000));
    assert!(n(1) - n(4) * small > q(1, 3));
    assert!(q(1, 2) > n(2) * small);
    assert!(n(2) * small < q(1, 2));
    for z in [q(861982568, 1000000000), q(861982569, 1000000000)] {
        let b = q(3, 2) / (n(11) - z);
        for sig in [
            q(154126102745, 1000000000000),
            q(154126102746, 1000000000000),
        ] {
            for cutoff in [q(139, 100), n(5)] {
                let rate = b / cutoff;
                for core in [n(1), q(1, 2)] {
                    let kappa = (core + rate + sig / n(2)) / (n(11) - z);
                    let exponent = core + rate - kappa;
                    assert_eq!(exponent, (n(10) - z) * kappa - sig / n(2));
                    let target = if core == n(1) { q(99, 100) } else { q(55, 100) };
                    assert!(exponent < target);
                    let tight = if cutoff == n(5) {
                        if core == n(1) {
                            q(921, 1000)
                        } else {
                            q(470, 1000)
                        }
                    } else if core == n(1) {
                        q(9898, 10000)
                    } else {
                        q(54, 100)
                    };
                    assert!(exponent < tight);
                    let power = |rate: Q| core + rate - (core + rate + sig / n(2)) / (n(11) - z);
                    if core == n(1) {
                        assert!(power(b / q(138, 100)) > target);
                        assert!(power(n(2) * b / q(139, 100)) > target);
                    }
                    println!(
                        "cutoff {cutoff:?}, baseline {core:?}, H exponent {} ppm (floor)",
                        exponent.ppm()
                    );
                }
            }
        }
        for list in [100, 22] {
            let check = |r: Q| {
                assert!(r > b);
                (r - b).ppm()
            };
            for x in [n(0), near] {
                let y = b - q(333, 250) * x;
                assert!(y > q(7, 9) * x && y <= b);
                assert_eq!(y + q(4, 3) * x, b + x / n(750));
                assert!(q(3, 2) - (n(10) - z) * y - q(25, 3) * x >= b + n(3) * x);
                check(n(1) - q(28, 5) * y - q(25, 3) * x);
                check(n(2) - n(10) * y - q(58, 9) * x);
            }
            let mut margins = vec![
                check(q(1, 7) + q(2, 9) * near),
                check(q(8, 9) * small),
                check(n(1) - small - q(7, list)),
            ];
            for x in [mid, small] {
                let y = q(142, 1000) - q(85, 100) * x;
                assert!(y > n(0) && y < b);
                for saving in [
                    y + x,
                    n(1) - n(6) * y - n(5) * x,
                    q(3, 2) - n(10) * y - n(5) * x,
                ] {
                    margins.push(check(saving));
                }
            }
            for cost in [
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
                margins.push(check(n(2) - cost));
            }
            for x in [near, mid] {
                let y = q(1, 7) - q(10, 9) * x;
                assert!(y > q(7, 9) * x && y < b);
                let bridge = q(1, 7) + q(2, 9) * x;
                assert_eq!(y + q(4, 3) * x, bridge);
                assert_eq!(n(1) - n(6) * y - q(58, 9) * x, bridge);
                assert_eq!(q(3, 2) - q(19, 2) * y - q(31, 3) * x, bridge);
                assert!(n(2) - n(10) * y - q(58, 9) * x > bridge);
                assert!(n(10) - z < q(19, 2));
            }
            println!(
                "list 1/{list} at {z:?}, smallest tested off-range margin {} ppm",
                margins.iter().min().unwrap()
            );
        }
    }
}

//! Complete counts for two quadratic Weil restrictions. No curve group operations.
use std::ops::{Add, Mul, Neg};

const Q: i32 = 17;
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct K(i32, i32); // a+b*u, u^2=3
const ZERO: K = K(0, 0);
const U: K = K(0, 1);

fn k(a: i32, b: i32) -> K {
    K(a.rem_euclid(Q), b.rem_euclid(Q))
}
impl Add for K {
    type Output = Self;
    fn add(self, r: Self) -> Self {
        k(self.0 + r.0, self.1 + r.1)
    }
}
impl Mul for K {
    type Output = Self;
    fn mul(self, r: Self) -> Self {
        k(self.0 * r.0 + 3 * self.1 * r.1, self.0 * r.1 + self.1 * r.0)
    }
}
impl Neg for K {
    type Output = Self;
    fn neg(self) -> Self {
        k(-self.0, -self.1)
    }
}
impl K {
    fn conjugate(self) -> Self {
        k(self.0, -self.1)
    }
    fn index(self) -> usize {
        (Q * self.0 + self.1) as usize
    }
}
type Point = Option<(K, K)>; // None is infinity.
fn sigma(p: Point) -> Point {
    p.map(|(x, y)| (x.conjugate(), y.conjugate()))
}

// Direct expansion in base-field integers, independent of field multiplication.
fn points(field: &[K], a: i32, K(b, c): K) -> Vec<Point> {
    assert_ne!(k(4 * a.pow(3) + 27 * (b * b + 3 * c * c), 54 * b * c), ZERO);
    let mut pts = vec![None];
    for &x @ K(r, s) in field {
        let rhs = k(
            r.pow(3) + 9 * r * s * s + a * r + b,
            3 * r * r * s + 3 * s.pow(3) + a * s + c,
        );
        for &y @ K(h, j) in field {
            if k(h * h + 3 * j * j, 2 * h * j) == rhs {
                pts.push(Some((x, y)));
            }
        }
    }
    pts
}

fn main() {
    assert!(!(0..Q).any(|x| x * x % Q == 3));
    let field: Vec<_> = (0..Q).flat_map(|x| (0..Q).map(move |y| K(x, y))).collect();
    let mut square = [false; 289];
    for &x in &field {
        square[(x * x).index()] = true;
        assert_eq!((0..Q).fold(K(1, 0), |a, _| a * x), x.conjugate());
    }
    assert_eq!(square.iter().filter(|&&v| v).count(), 145);
    assert!(!square[U.index()]);
    let roots = |v: K| {
        if v == ZERO {
            1
        } else if square[v.index()] {
            2
        } else {
            0
        }
    };
    for (name, a, b, t, n4) in [
        ("simple", 1, K(5, 1), -1, 84099),
        ("control", 2, K(2, 0), -33, 83011),
    ] {
        let left = points(&field, a, b);
        let right = points(&field, a, b.conjugate());
        assert_eq!(left.len(), right.len());
        let mut rational = 0;
        let mut theta = 0;
        for &p in &left {
            assert!(right.contains(&sigma(p)));
            for &r in &right {
                if (sigma(r), sigma(p)) == (p, r) {
                    rational += 1;
                    if p.is_none() || r.is_none() {
                        assert_eq!((p, r), (None, None));
                        theta += 1;
                    }
                }
            }
        }
        assert_eq!((rational, theta), (left.len(), 1));
        let n = rational as i32;
        assert_eq!(Q * Q + 1 - n, t);
        assert_ne!(t % Q, 0);

        // Independent K count, then all x=r+s*v with v^2=u in the quartic field.
        let mut quadratic = 1;
        let mut quartic = 1;
        for &r in &field {
            let base = r * r + K(a, 0);
            quadratic += roots(r * base + b);
            for &s in &field {
                let w = U * s * s;
                let real = r * (base + K(3, 0) * w) + b;
                let imag = s * (base + K(2, 0) * r * r + w);
                quartic += roots(real * real + -(U * imag * imag)); // relative norm
            }
        }
        assert_eq!(quadratic, n);
        assert_eq!(quartic, n4);
        assert_eq!(quartic, Q.pow(4) + 1 - t * t + 2 * Q * Q);
        let traces: Vec<_> = (-2 * Q..=2 * Q).filter(|s| s * s == 2 * Q + t).collect();
        if b == b.conjugate() {
            let m = left.iter().filter(|&&p| sigma(p) == p).count();
            assert_eq!(m, 19);
            assert_eq!(traces, [-1, 1]);
            assert!(traces.contains(&(Q + 1 - m as i32)));
            println!("split control over k  A={} D={}", m * m, 2 * m - 1);
        } else {
            assert!(traces.is_empty());
        }
        println!(
            "{name}  E(K)={n} E(L)={quartic} t={t} 2q+t={} traces={traces:?}",
            2 * Q + t
        );
        println!(
            "  exchanged  A(k)={rational} D(k)={theta} D(K)={}",
            2 * n - 1
        );
    }
}

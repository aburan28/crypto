//! Independent finite certificate for the minimum degree.
//! K = F_17[u]/(u^2-3). Polynomial coefficients are constant first.
use std::ops::{Add, Mul, Sub};
#[derive(Copy, Clone, PartialEq, Eq, Debug)]
struct K(i32, i32);
fn k(a: i32, b: i32) -> K {
    K(a.rem_euclid(17), b.rem_euclid(17))
}
fn n(a: i32) -> K {
    k(a, 0)
}
impl Add for K {
    type Output = K;
    fn add(self, y: K) -> K {
        k(self.0 + y.0, self.1 + y.1)
    }
}
impl Sub for K {
    type Output = K;
    fn sub(self, y: K) -> K {
        k(self.0 - y.0, self.1 - y.1)
    }
}
impl Mul for K {
    type Output = K;
    fn mul(self, y: K) -> K {
        k(self.0 * y.0 + 3 * self.1 * y.1, self.0 * y.1 + self.1 * y.0)
    }
}
impl K {
    fn pow(self, e: usize) -> K {
        (0..e).fold(n(1), |p, _| p * self)
    }
}
fn field() -> impl Iterator<Item = K> {
    (0..17).flat_map(|a| (0..17).map(move |b| K(a, b)))
}
fn val_deriv(c: &[K], x: K) -> (K, K) {
    c.iter()
        .rev()
        .fold((n(0), n(0)), |(v, d), &z| (x * v + z, x * d + v))
}
fn curve(a: K, b: K, j: K) {
    let t = n(4) * a.pow(3);
    let den = t + n(27) * b * b;
    assert_ne!(den, n(0));
    assert_eq!(j * den, n(1728) * t);
    let points = 1 + field()
        .map(|x| field().filter(|&y| y * y == x.pow(3) + a * x + b).count())
        .sum::<usize>();
    assert_eq!(points, 291);
}
// The smooth completion has two rational points at infinity, both unramified.
fn curve_counts() {
    for x in 0..17 {
        assert_ne!((x * x * x + x + 3) % 17, 0);
        assert_ne!((x * x * x + 8 * x + 14) % 17, 0);
    }
    let (mut n1, mut n2) = (2, 2);
    for x in field() {
        let y2 = (x.pow(3) + x + n(3)) * (x.pow(3) + n(8) * x + n(14));
        let roots = field().filter(|&y| y * y == y2).count();
        let c = y2.pow(144);
        assert_eq!(
            c,
            if roots == 2 {
                n(1)
            } else if roots == 1 {
                n(0)
            } else {
                n(-1)
            }
        );
        n2 += roots;
        if x.1 == 0 {
            n1 += (0..17).filter(|&y| n(y * y) == y2).count();
        }
    }
    assert_eq!((n1, n2), (18, 292));
    assert_eq!((n1 * n1 + n2) / 2 - 17, 291);
    println!("curve points including infinity: {n1} over 17, {n2} over 289");
    println!("theta over 17: restriction=1, Jacobian={n1}; both surfaces have 291 points");
}

// Confirm the identities before and after the two degree-two covers.
fn covers() {
    let (a, b, c, d) = (K(10, 1), n(13), n(13), K(10, 16));
    for w in field() {
        let den = n(1) - w;
        let x = n(7) * den + K(0, 3) * (n(1) + w);
        let factor = |r, s| x.pow(3) + n(r) * x * den.pow(2) + n(s) * den.pow(3);
        let sextic = a * w.pow(6) + b * w.pow(4) + c * w * w + d;
        assert_eq!(factor(1, 3) * factor(8, 14), sextic);
        // T=w^2, X=aT+b/3, Z=aY. In F17, 1/3=6.
        let short_x = a * w * w + n(6) * b;
        assert_eq!(
            a * a * sextic,
            short_x.pow(3) + K(0, 13) * short_x + K(4, 1)
        );
    }
}

// E -> C. A flex with abscissa z generates the stable kernel.
fn three() {
    let z = K(7, 4);
    let e = |x: K| x.pow(3) + x + K(5, 1);
    let y2 = e(z);
    let t = n(3) * z * z + n(1);
    assert_ne!(y2, n(0));
    assert_eq!(t * t, n(12) * z * y2);
    let (a, b) = (n(1) - n(10) * t, K(5, 1) - n(14) * (n(2) * y2 + z * t));
    assert_eq!((a, b), (K(5, 3), K(14, 13)));
    for x in field() {
        let den = x - z;
        let num = x * den * den + n(2) * t * den + n(4) * y2;
        let dy = den.pow(3) - n(2) * t * den - n(8) * y2;
        assert_eq!(
            dy * dy * e(x),
            num.pow(3) + a * num * den.pow(4) + b * den.pow(6)
        );
    }
    println!("double covers, elliptic models and degree-three quotient OK");
}

// Carry out computations in K[z]/(z^2-s*z+p).
type Pair = (K, K);
fn mul((a, b): Pair, (c, d): Pair, s: K, p: K) -> Pair {
    (a * c - p * b * d, a * d + b * c + s * b * d)
}
fn rem(poly: &[K], s: K, p: K) -> Pair {
    poly.iter()
        .rev()
        .fold((n(0), n(0)), |(a, b), &c| (c - b * p, a + b * s))
}
fn five() {
    let (a, b) = (K(5, 3), K(14, 13));
    curve(n(1), K(5, 1), K(4, 12));
    curve(a, b, K(13, 2));
    curve(K(0, 13), K(4, 1), K(6, 5));
    curve(K(0, 4), K(4, 16), K(6, 12));
    let (s, p) = (K(7, 3), K(9, 4));
    let h = [p, n(0) - s, n(1)];
    let num = [K(1, 15), K(5, 7), K(11, 10), K(3, 11), K(3, 11), n(1)];
    assert!(field().all(|x| val_deriv(&h, x).0 != n(0)));
    assert_ne!(rem(&num, s, p), (n(0), n(0)));
    let rhs = rem(&[b, a, n(0), n(1)], s, p);
    assert_ne!(rhs, (n(0), n(0)));
    // Doubling exchanges the two roots of h. Each point therefore has order 5.
    let tangent = rem(&[a, n(0), n(3)], s, p);
    assert_eq!(
        mul(tangent, tangent, s, p),
        mul(rhs, (n(4) * s, n(4)), s, p)
    );
    // Velu sums over both abscissas, each occurring twice.
    let s2 = s * s - n(2) * p;
    let s3 = s * s * s - n(3) * s * p;
    let ap = a - n(10) * (n(3) * s2 + n(2) * a);
    let bp = b - n(14) * (n(5) * s3 + n(3) * a * s + n(4) * b);
    assert_eq!((ap, bp), (K(1, 11), n(7)));
    let lambda = K(11, 4);
    assert_eq!(
        (lambda.pow(4) * ap, lambda.pow(6) * bp),
        (K(0, 13), K(4, 1))
    );
    // Separate verification without the subgroup formulas: x'=N/H^2,
    // y'=y*(N'H-2NH')/H^3. Both sides have degree at most 15.
    for x in field() {
        let (v, dv) = val_deriv(&num, x);
        let (w, dw) = val_deriv(&h, x);
        let dy = dv * w - n(2) * v * dw;
        assert_eq!(
            (x.pow(3) + a * x + b) * dy * dy,
            v.pow(3) + ap * v * w.pow(4) + bp * w.pow(6)
        );
    }
    println!("degree 5: two-cycle, quotient, scaling and 289 polynomial evaluations OK");
}
fn bounds() {
    let mut reduced = vec![];
    let mut survivors = vec![];
    for d in (4..=36).step_by(4) {
        for x in 1..=21 {
            if x * x > 12 * d {
                continue;
            }
            for y in 0..=4 {
                if x * x - 33 * y * y != d {
                    continue;
                }
                reduced.push((d, x, y));
                for m in 0..=x {
                    let z = 2 * x - m;
                    if m * z < 33 * y * y {
                        continue;
                    }
                    // Necessary elliptic conditions proved in the accompanying note.
                    assert!(z <= 15);
                    let allowed = |v| matches!(v, 0 | 5 | 7 | 11 | 15);
                    if allowed(m) && allowed(z) && (m, z) != (7, 7) {
                        survivors.push((d, m, z));
                    }
                }
            }
        }
    }
    println!("(degree, x, |y|) = {reduced:?}");
    assert_eq!(
        reduced,
        [(4, 2, 0), (12, 12, 2), (16, 4, 0), (16, 7, 1), (36, 6, 0)]
    );
    assert_eq!(survivors, [(36, 5, 7)]);
    println!("remaining (degree, m, n) = {survivors:?}");
    for (modulus, expected) in [
        (2, vec![]),
        (3, vec![1]),
        (5, vec![2]),
        (7, vec![3]),
        (9, vec![]),
        (13, vec![]),
        (49, vec![]),
    ] {
        let roots: Vec<_> = (0..modulus)
            .filter(|x| (x * x + x + 289) % modulus == 0)
            .collect();
        assert_eq!(roots, expected);
        println!("roots mod {modulus} = {roots:?}");
    }
}
fn descent_plane() {
    // Identify the two axes by Frobenius. Its square cycles the three
    // nonzero vectors on each axis, so P(x,y)=(F(y),x).
    let pi = |z: usize| [0, 2, 3, 1][z >> 2] + 4 * (z & 3);
    let mut planes = 0;
    let mut stable = 0;
    for a in 1..16 {
        for b in (a + 1)..16 {
            let c = a ^ b;
            if c <= b {
                continue;
            }
            planes += 1;
            let plane = [a, b, c];
            if plane.iter().all(|&x| plane.contains(&pi(x))) {
                stable += 1;
                assert!(plane.iter().all(|&x| pi(pi(pi(x))) == x));
            }
        }
    }
    assert_eq!((planes, stable), (35, 1));
    println!("two-torsion planes = {planes}, stable = {stable}");
}
fn main() {
    assert!(!(0..17).any(|x| x * x % 17 == 3));
    curve_counts();
    covers();
    three();
    bounds();
    five();
    descent_plane();
}

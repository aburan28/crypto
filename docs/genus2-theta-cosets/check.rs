//! Base-field theta distribution on the 321-point example of #8478.
//! Field arithmetic, point addition and M adapted from ../genus2-theta-fixed/check.rs.
use std::collections::BTreeSet;
use std::ops::{Add, Mul, Sub};

// Quadratic arithmetic adapted from ../genus2-theta-isogeny/check.rs.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
struct K(i32, i32);
const Z: K = K(0, 0);
const I: K = K(1, 0);
const U: K = K(0, 1);
const B: K = K(2, 3);
fn k(a: i32, b: i32) -> K {
    K(a.rem_euclid(17), b.rem_euclid(17))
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
    fn bar(self) -> Self {
        k(self.0, -self.1)
    }
    fn inv(self) -> Self {
        assert_ne!(self, Z);
        let mut v = I;
        for _ in 0..287 {
            v = v * self;
        }
        v
    }
}
fn field() -> impl Iterator<Item = K> {
    (0..17).flat_map(|a| (0..17).map(move |b| K(a, b)))
}
fn rhs(x: K) -> K {
    x * x * x + U * x + B
}
const M: [K; 4] = [I, K(0, 5), K(0, 13), I];
type Point = Option<(K, K)>;
fn add(p: Point, q: Point) -> Point {
    let (Some((x, y)), Some((u, v))) = (p, q) else {
        return p.or(q);
    };
    if x == u && y + v == Z {
        return None;
    }
    let slope = if x == u {
        (K(3, 0) * x * x + U) * (y + y).inv()
    } else {
        (v - y) * (u - x).inv()
    };
    let w = slope * slope - x - u;
    Some((w, slope * (x - w) - y))
}
fn mobius(x: Option<K>) -> Option<K> {
    let [a, b, c, d] = M;
    let (h, k) = x.map_or((a, c), |v| (a * v + b, c * v + d));
    (k != Z).then(|| h * k.inv())
}
fn mul(mut n: u32, mut p: Point) -> Point {
    let mut t = None;
    while n != 0 {
        if n % 2 == 1 {
            t = add(t, p);
        }
        p = add(p, p);
        n /= 2;
    }
    t
}
fn group() -> BTreeSet<Point> {
    let mut g = BTreeSet::from([None]);
    for x in field() {
        let f = rhs(x);
        for y in field() {
            if y * y == f {
                g.insert(Some((x, y)));
            }
        }
    }
    assert_eq!(g.len(), 321);
    g
}
// On rational pairs (P,P) the inverse of (X-18Y,2Y) gives (10P,161P).
fn diagonal(g: &BTreeSet<Point>) -> BTreeSet<Point> {
    let xz = |p: Point| p.map_or((I, Z), |(x, _)| (x, I));
    g.iter()
        .copied()
        .filter(|&p| {
            let (x, z) = xz(mul(10, p));
            let (v, w) = xz(mul(161, p));
            (x + K(0, 5) * z) * w == v.bar() * (K(0, 13) * x + z)
        })
        .collect()
}
// Start upstairs. Keep exactly those image pairs fixed by descent.
fn upstairs(g: &BTreeSet<Point>) -> BTreeSet<Point> {
    let mut out = BTreeSet::new();
    for &x in g {
        let image = mobius(x.map(|(u, _)| u));
        for &y in g {
            if image != y.map(|(v, _)| v.bar()) {
                continue;
            }
            let q = add(y, y);
            if x == add(q, mul(18, y)) {
                assert!(out.insert(q));
            }
        }
    }
    out
}
fn third(i: usize) -> Point {
    mul(i as u32, Some((K(13, 5), K(7, 5))))
}
fn verify() {
    let g = group();
    let c = diagonal(&g);
    assert_eq!(upstairs(&g), c);
    assert_eq!(c.len(), 18);
    assert!(!c.contains(&None));
    assert!(g.contains(&third(1)) && third(3).is_none());
    let h: BTreeSet<_> = g.iter().map(|&x| mul(3, x)).collect();
    assert_eq!(h.len(), 107);
    let classes: [BTreeSet<_>; 3] =
        std::array::from_fn(|i| h.iter().map(|&v| add(v, third(i))).collect());
    assert_eq!(
        classes.iter().flatten().copied().collect::<BTreeSet<_>>(),
        g
    );
    for (i, class) in classes.iter().enumerate() {
        assert!(class.iter().all(|&p| mul(107, p) == third((2 * i) % 3)));
    }
    println!(
        "q=17 |G|={} |3G|={} |C(k)|={} pairs={}",
        g.len(),
        h.len(),
        c.len(),
        g.len() * g.len()
    );
    for (i, class) in classes.iter().enumerate() {
        let mut xs: Vec<_> = class.intersection(&c).map(|p| p.unwrap().0).collect();
        xs.sort();
        println!("3G + {i}T: {} points, x with multiplicity {xs:?}", xs.len());
    }
    for &t in &g {
        let counts = classes
            .each_ref()
            .map(|class| c.iter().filter(|&&p| class.contains(&add(p, t))).count());
        assert_eq!(counts, [6; 3]);
        assert_eq!(classes.iter().filter(|class| class.contains(&t)).count(), 1);
    }
    println!(
        "All {} translations: smooth [6, 6, 6], product a permutation of [1, 0, 0]",
        g.len()
    );
}
fn main() {
    verify();
}
#[test]
fn distribution() {
    verify();
}
#[test]
fn pole_and_infinity() {
    assert_eq!(mobius(None), Some(K(0, 7)));
    assert_eq!(mobius(Some(K(0, 10))), None);
}
#[test]
fn no_extra_torsion() {
    let g = group();
    assert!(g.iter().all(|&p| mul(321, p).is_none()));
    assert_eq!(g.iter().filter(|&&p| mul(3, p).is_none()).count(), 3);
}

//! Exact, offline arithmetic for the fixed-surface note. No external data.
use num_bigint::BigUint;
use num_integer::Integer;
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

// Reduce products in K[r]/(r^3 + u r + 2 + 3u).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct L([K; 3]);
fn l(a: K) -> L {
    L([a, Z, Z])
}
impl Add for L {
    type Output = L;
    fn add(self, y: L) -> L {
        L(std::array::from_fn(|i| self.0[i] + y.0[i]))
    }
}
impl Mul for L {
    type Output = L;
    fn mul(self, y: L) -> L {
        let mut c = [Z; 5];
        for i in 0..3 {
            for j in 0..3 {
                c[i + j] = c[i + j] + self.0[i] * y.0[j];
            }
        }
        for i in (3..=4).rev() {
            c[i - 3] = c[i - 3] - B * c[i];
            c[i - 2] = c[i - 2] - U * c[i];
        }
        L([c[0], c[1], c[2]])
    }
}
impl L {
    fn pow(mut self, mut e: u32) -> Self {
        let mut v = l(I);
        while e > 0 {
            if e % 2 == 1 {
                v = v * self;
            }
            self = self * self;
            e /= 2;
        }
        v
    }
}
type Mat = [L; 4];
fn times([a, b, c, d]: Mat, [e, f, g, h]: Mat) -> Mat {
    [a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h]
}
fn trans(r: L, a: K) -> Mat {
    [r, r * r + r * r + l(a), l(I), l(Z - I) * r]
}
const M: [K; 4] = [I, K(0, 5), K(0, 13), I];
fn graph(m: [K; 4]) -> bool {
    let [a, b, c, d] = m;
    if a * d - b * c == Z || c == Z {
        return false;
    }
    let mut r = L([Z, I, Z]);
    let mut scale = L([K(12, 2), K(0, 6), K(4, 0)]);
    for _ in 0..3 {
        let v = r.pow(17 * 17 * 17);
        if v + r.pow(17) + r.pow(17u32.pow(5)) != l(Z) {
            return false;
        }
        if times(m.map(l), trans(r, U)) != times(trans(v, U.bar()), m.map(l)).map(|x| x * scale) {
            return false;
        }
        let top = l(a) * r + l(b);
        let bot = l(c) * r + l(d);
        if bot == l(Z)
            || top.pow(3) + l(U.bar()) * top * bot.pow(2) + l(B.bar()) * bot.pow(3) == l(Z)
        {
            return false;
        }
        r = r.pow(289);
        scale = scale.pow(289);
    }
    rhs((a * c.inv()).bar()) != Z
}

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
fn enumerate() -> Vec<Point> {
    let mut pts = vec![None];
    for x in field() {
        assert_ne!(rhs(x), Z);
        for y in field() {
            if y * y == rhs(x) {
                pts.push(Some((x, y)));
            }
        }
    }
    assert_eq!(pts.len(), 321);
    // The first 321 distinct multiples give an independent coordinate table.
    for &g in &pts[1..] {
        let mut table = vec![None];
        let mut p = g;
        while p.is_some() && table.len() <= 321 {
            table.push(p);
            p = add(p, g);
        }
        if table.len() == 321 && p.is_none() {
            let set: BTreeSet<_> = table.iter().copied().collect();
            assert_eq!(set, pts.into_iter().collect());
            return table;
        }
    }
    panic!("missing full table")
}
fn image(table: &[Point], conjugate: bool) -> BTreeSet<(usize, usize)> {
    let mut out = BTreeSet::new();
    let mut seen = BTreeSet::new();
    for (x, p) in table.iter().enumerate() {
        let left = mobius(p.map(|v| v.0));
        for (y, q) in table.iter().enumerate() {
            // Coordinates (X,Y) encode (X, sigma Y). Map by p, reducing mod 321.
            let pair = ((x + 321 - 18 * y % 321) % 321, 2 * y % 321);
            assert!(seen.insert(pair));
            if left == q.map(|v| if conjugate { v.0.bar() } else { v.0 }) {
                out.insert(pair);
            }
        }
    }
    assert_eq!(seen.len(), 103041);
    out
}
fn check17() {
    assert!(field().filter(|&x| x != Z).all(|x| x * x.inv() == I));
    assert!(graph(M));
    let table = enumerate();
    let out = image(&table, true);
    assert_eq!(out.len(), 352);
    assert!(out.iter().all(|&(i, j)| out.contains(&(j, i))));
    let fixed: Vec<_> = out
        .iter()
        .filter(|(i, j)| i == j)
        .map(|&(i, _)| i)
        .collect();
    assert_eq!(fixed.len(), 18);
    assert!(!fixed.contains(&0));
    let mut xs = BTreeSet::new();
    for (i, p) in table.iter().enumerate() {
        let x = table[10 * i % 321].map(|v| v.0);
        let y = table[161 * i % 321].map(|v| v.0.bar());
        assert_eq!(fixed.contains(&i), mobius(x) == y);
        if fixed.contains(&i) {
            xs.insert(p.unwrap().0);
        }
    }
    assert_eq!(xs.len(), 9);
    println!("q=17: 321 points, 3 graph identities, 0 common branch values");
    println!(
        "103041 pairs: smooth theta K/k = {}/{}, axes K/k = {}/1",
        out.len(),
        fixed.len(),
        2 * table.len() - 1
    );
    println!("First coordinates on the fixed locus: {xs:?}");
}

// Over F_31[i], i^2 = -1, use the quadratic character of the norm.
fn check31() {
    for (a, b, e, j, k) in [(0i64, 1, 5, 0, 0), (1, 5, 14, 20, 17)] {
        let r = 4 * a * a * a + 27 * (b * b - e * e);
        let s = 54 * b * e;
        assert_ne!((r * r + s * s) % 31, 0);
        assert_eq!((j * r - k * s - 1728 * 4 * a * a * a) % 31, 0);
        assert_eq!((j * s + k * r) % 31, 0);
        let mut count = 962;
        for x in 0..31i64 {
            for y in 0..31i64 {
                let u = x * x * x - 3 * x * y * y + a * x + b;
                let v = 3 * x * x * y - y * y * y + a * y + e;
                let norm = (u * u + v * v) % 31;
                count += match (0..15).fold(1, |z, _| z * norm % 31) {
                    0 => 0,
                    1 => 1,
                    30 => -1,
                    _ => unreachable!(),
                };
            }
        }
        assert_eq!(count, 1021);
        println!("q=31: a={a}, b={b}+{e}i, j={j}+{k}i, #E(K)={count}");
    }
}

fn pocklington(q: &BigUint, w: u32) -> bool {
    let f = (BigUint::from(5u32) << 31usize) * BigUint::from(3u32).pow(61);
    let one = BigUint::from(1u32);
    if q <= &one {
        return false;
    }
    let n = q - &one;
    let a = BigUint::from(w);
    n.is_multiple_of(&f)
        && &f * &f > *q
        && a.modpow(&n, q) == one
        && [2u32, 3, 5].into_iter().all(|p| {
            let x = a.modpow(&(&n / p), q);
            x >= one && (x - &one).gcd(q) == one
        })
}
fn large() {
    let h = (BigUint::from(1u32) << 31usize) * BigUint::from(3u32).pow(61);
    let q = &h * &h + &h + 1u32;
    assert_eq!(q.bits(), 256);
    assert!(pocklington(&q, 13));
    let m = &h * 2u32 + 1u32;
    assert_eq!(&m * &m, &q * 4u32 - 3u32);
    let minus_t = &q * 2u32 - 3u32;
    let abs_disc = &q * &q * 4u32 - &minus_t * &minus_t;
    assert_eq!(abs_disc, &m * &m * 3u32);
    assert_eq!(m.gcd(&q), BigUint::from(1u32));
    println!("Pocklington passed for witness 13, factors 2, 3, 5");
    println!("256-bit q = {q}\nm = {m}\ntrace = -{minus_t}\ndiscriminant = -{abs_disc}");
    println!("surface count = {}", &q * &q + &minus_t + 1u32);
    println!("smooth theta over k = {}", &q + 1u32);
    println!("smooth theta over K = {}", &q * &q + &minus_t * 2u32 + 1u32);
}
fn main() {
    check17();
    check31();
    large();
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn arithmetic() {
        main();
    }
    #[test]
    fn wrong_graph() {
        let [a, b, c, d] = M;
        assert!(!graph([a, Z - b, Z - c, d]));
    }
    #[test]
    fn missing_conjugation() {
        let out = image(&enumerate(), false);
        assert!(out.iter().any(|&(i, j)| !out.contains(&(j, i))));
    }
    #[test]
    fn false_certificates() {
        let h = (BigUint::from(1u32) << 31usize) * BigUint::from(3u32).pow(61);
        let q = &h * &h + &h + 1u32;
        assert!(!pocklington(&q, 1));
        assert!(!pocklington(&(&q + 2u32), 13));
    }
}

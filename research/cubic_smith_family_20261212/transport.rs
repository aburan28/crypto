//! Follow a difference [R]-[-R] through both correspondences.
use crate::{canonical::powers, carrier::*, field::*, smith::Map};
type Point = (K, K);
type Plane = [K; 3];
fn add(p: Option<Point>, q: Option<Point>, b: K) -> Option<Point> {
    let (Some((x, y)), Some((v, w))) = (p, q) else {
        return p.or(q);
    };
    let [_, a, d] = roots();
    let m = if x == v {
        if y == -w {
            return None;
        }
        (f(3) * x.sq() - f(2) * (a + b + d) * x + a * b + a * d + b * d) * (f(2) * y).inv()
    } else {
        (w - y) * (v - x).inv()
    };
    let z = m.sq() + a + b + d - x - v;
    Some((z, m * (x - z) - y))
}
fn mul(r: Point, mut n: i64, b: K) -> Option<Point> {
    let (mut x, mut y) = (Some(r), None);
    while n > 0 {
        if n % 2 == 1 {
            y = add(y, x, b)
        }
        x = add(x, x, b);
        n /= 2
    }
    y
}
fn check(c: &[K], p: Plane) {
    assert_ne!(p, [Z; 3]);
    let v = c.iter().zip(powers(4)).fold(Z, |s, (&x, e)| {
        s + x * p[0].pow(e[0] as i64) * p[1].pow(e[1] as i64) * p[2].pow(e[2] as i64)
    });
    assert_eq!(v, Z)
}

// Seek a representative with every point split over K. No density
// statement is made about this optional simplification.
fn lifts(g: Map, h: Source, k: usize, s: K, w: K, c: &[K]) -> Option<[Plane; 2]> {
    if g.den(s) == Z {
        return None;
    }
    let t = g.value(s);
    let a = g.n[2] - t * g.d[2] + s;
    let b = g.n[1] - t * g.d[1] + a * s;
    let r = (a.sq() - f(4) * b).sqrt()?;
    if r == Z || g.derivative(s, t) == Z {
        return None;
    }
    let x = (-a + r) * f(2).inv();
    let y = -a - x;
    assert_eq!(g.value(x), t);
    assert_eq!(g.value(y), t);
    let u = carrier(x, h.b).sqrt()?;
    if u == Z {
        return None;
    }
    let mut prod = g.alpha(h, k).sqrt().unwrap();
    for z in roots() {
        prod = prod * (t - g.value(z))
    }
    let v = prod * (w * u).inv();
    assert_eq!(v.sq(), carrier(y, h.b));
    if v == Z {
        return None;
    }
    let term = |z: K, w: K, j: usize| z.pow(j as i64) * g.den(z) * (g.derivative(z, t) * w).inv();
    let points = [O, -O].map(|sign| {
        let p = std::array::from_fn(|j| term(s, w, j) + sign * (term(x, u, j) + term(y, v, j)));
        check(c, p);
        p.map(|z| z * p.iter().find(|&&z| z != Z).unwrap().inv())
    });
    assert_ne!(points[0], points[1]);
    Some(points)
}

pub fn transport(g: Map, h: Source, k: usize, c: &[K]) -> (Point, [Vec<Plane>; 2]) {
    let [_, a, d] = roots();
    let ell = largest_prime(h.order);
    let mut first = vec![None; Q as usize];
    let index = |K([a, b, c]): K| (a + P * b + P * P * c) as usize;
    for s in K::all().filter(|&s| den(s) != Z) {
        first[index(num(s) * den(s).inv())].get_or_insert(s);
    }
    for z in K::all() {
        let Some(v) = ((z - h.b) * (z - a) * (z - d)).sqrt() else {
            continue;
        };
        let Some((x, y)) = mul((z, v), h.order / ell, h.b) else {
            continue;
        };
        assert_eq!(y.sq(), (x - h.b) * (x - a) * (x - d));
        assert_eq!(mul((x, y), ell, h.b), None);
        let Some(s) = first[index(x)] else {
            continue;
        };
        let mut pre = vec![s];
        for u in roots() {
            pre.push(u + f(3) * u.sq() * (s - u).inv())
        }
        let mut image = [vec![], vec![]];
        for (i, &r) in pre.iter().enumerate() {
            assert!(!pre[..i].contains(&r));
            assert_eq!(num(r), x * den(r));
            let w = y * den(r).sq() * (l(r, a) * l(r, d)).inv();
            assert_eq!(w.sq(), carrier(r, h.b));
            let Some(p) = lifts(g, h, k, r, w, c) else {
                break;
            };
            image[0].extend(p);
            image[1].extend(lifts(g, h, k, r, -w, c).unwrap());
        }
        if image[0].len() == 8 {
            for side in &mut image {
                let first = side.clone();
                for p in first {
                    let q = p.map(|a| a.pow(P));
                    let r = q.map(|a| a.pow(P));
                    assert_eq!(p, r.map(|a| a.pow(P)));
                    check(c, q);
                    check(c, r);
                    side.extend([q, r]);
                }
            }
            return ((x, y), image);
        }
    }
    panic!("no fully split representative")
}

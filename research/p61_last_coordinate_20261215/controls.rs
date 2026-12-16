//! Fixed four-label controls on the curve y^2 = x^3+x+1.
//! The polynomial calculation retains all terms in both s and T.
use std::collections::BTreeMap;
type Poly = BTreeMap<(usize, usize), i64>; // coefficients of s^i T^j

fn add(p: i64, terms: &[(i64, &Poly)]) -> Poly {
    let mut c = Poly::new();
    for &(a, b) in terms {
        for (&ij, &x) in b {
            *c.entry(ij).or_default() += a * x;
        }
    }
    c.retain(|_, v| {
        *v = v.rem_euclid(p);
        *v != 0
    });
    c
}

fn mul(p: i64, a: &Poly, b: &Poly) -> Poly {
    let mut c = Poly::new();
    for (&(i, j), &x) in a {
        for (&(k, l), &y) in b {
            *c.entry((i + k, j + l)).or_default() += x * y;
        }
    }
    c.retain(|_, v| {
        *v = v.rem_euclid(p);
        *v != 0
    });
    c
}

// Coefficients of U^2, UV, V^2 of K(x,y;U,V) with x,y finite.
// By symmetry K((U:V),y;x,1) gives the same binary quadratic.
fn k(p: i64, x: &Poly, y: &Poly) -> [Poly; 3] {
    let one = Poly::from([((0, 0), 1)]);
    let xy = mul(p, x, y);
    let sum = add(p, &[(1, x), (1, y)]);
    let dif = add(p, &[(1, x), (-1, y)]);
    let plus = add(p, &[(1, &xy), (1, &one)]);
    let minus = add(p, &[(1, &xy), (-1, &one)]);
    [
        mul(p, &dif, &dif),
        add(p, &[(-2, &mul(p, &plus, &sum)), (-4, &one)]),
        add(p, &[(1, &mul(p, &minus, &minus)), (-4, &sum)]),
    ]
}

// Shift X=t4*s+T before taking the homogeneous resultant of two quadratics.
// (aU²+bUV+cV², dU²+eUV+fV²) gives (af-cd)²-(ae-bd)(bf-ce).
fn shifted(p: i64, labels: [i64; 4]) -> (usize, Vec<i64>) {
    let [x, y, z, mut w] = labels.map(|t| Poly::from([((1, 0), t)]));
    w.insert((0, 1), 1);
    let [a, b, c] = k(p, &x, &y);
    let [d, e, f] = k(p, &z, &w);
    let det =
        |a: &Poly, b: &Poly, c: &Poly, d: &Poly| add(p, &[(1, &mul(p, a, d)), (-1, &mul(p, b, c))]);
    let u = det(&a, &c, &d, &f);
    let v = det(&a, &b, &d, &e);
    let w = det(&b, &c, &e, &f);
    let r = add(p, &[(1, &mul(p, &u, &u)), (-1, &mul(p, &v, &w))]);
    assert!(r.keys().all(|(i, j)| *j <= 4 && i + j <= 16));
    let first = r.keys().map(|&(_, j)| j).min().unwrap();
    let mut h = Vec::new();
    for (&(i, j), &value) in &r {
        if j == first {
            h.resize(i + 1, 0);
            h[i] = value;
        }
    }
    assert!(!h.is_empty() && h.len() - 1 <= 16 - first);
    (first, h)
}

// Repeated exact division by s-r also works in small characteristic.
fn order(p: i64, h: &[i64], r: i64) -> usize {
    let mut a = h.to_vec();
    while a.len() > 1 {
        for i in (1..a.len()).rev() {
            a[i - 1] = (a[i - 1] + r * a[i]) % p;
        }
        if a[0] != 0 {
            break;
        }
        a.remove(0);
    }
    h.len() - a.len()
}

type Point = (i64, i64);
fn rhs(p: i64, x: i64) -> i64 {
    (x * x * x + x + 1) % p
}
fn opposite(p: i64, a: Point, b: Point) -> bool {
    a.0 == b.0 && (a.1 + b.1) % p == 0
}

// Direct chord or tangent on these tiny prime fields. None denotes infinity.
fn chord(p: i64, a: Point, b: Point) -> Option<Point> {
    if opposite(p, a, b) {
        return None;
    }
    let (rise, run) = if a == b {
        (3 * a.0 * a.0 + 1, 2 * a.1)
    } else {
        (b.1 - a.1, b.0 - a.0)
    };
    let slope = (0..p)
        .find(|&m| (m * run - rise).rem_euclid(p) == 0)
        .unwrap();
    let x = (slope * slope - a.0 - b.0).rem_euclid(p);
    let y = (slope * (a.0 - x) - a.1).rem_euclid(p);
    assert_eq!(y * y % p, rhs(p, x));
    Some((x, y))
}

fn zero_sum(p: i64, [a, b, c, d]: [Point; 4]) -> bool {
    match (chord(p, a, b), chord(p, c, d)) {
        (None, None) => true,
        (Some(x), Some(y)) => opposite(p, x, y),
        _ => false,
    }
}

fn paired(p: i64, [a, b, c, d]: [Point; 4]) -> bool {
    (opposite(p, a, b) && opposite(p, c, d))
        || (opposite(p, a, c) && opposite(p, b, d))
        || (opposite(p, a, d) && opposite(p, b, c))
}

// Enumerate the sixteen independent signs only when every lift is nonzero.
fn events(p: i64, t: [i64; 4], s: i64) -> Option<(usize, usize)> {
    let xs = t.map(|v| (s * v) % p);
    let mut ys = [0; 4];
    for i in 0..4 {
        ys[i] = (1..p).find(|&y| y * y % p == rhs(p, xs[i]))?;
    }
    let (mut cancelled, mut extra) = (0, 0);
    for m in 0usize..16 {
        let pts =
            std::array::from_fn(|i| (xs[i], if (m >> i) & 1 == 0 { ys[i] } else { p - ys[i] }));
        let zero = zero_sum(p, pts);
        assert_eq!(zero, zero_sum(p, [pts[0], pts[2], pts[1], pts[3]]));
        if paired(p, pts) {
            assert!(zero);
            cancelled += 1;
        } else if zero {
            extra += 1;
        }
    }
    Some((cancelled, extra))
}
// k and the complete event list are also checked for the previously screened examples.
fn check(name: &str, p: i64, t: [i64; 4], expected_k: usize, expected_hits: &[i64]) {
    assert!(p > 3 && (2..p).all(|d| p % d != 0) && 31 % p != 0);
    assert!(t.iter().all(|&x| 0 < x && x < p));
    assert!((0..p).all(|x| rhs(p, x) != 0));
    let (k, h) = shifted(p, t);
    assert_eq!(k, expected_k);
    let degree = h.len() - 1;
    let ord0 = order(p, &h, 0);
    let mut all_ord = 0;
    let mut eligible_ord = 0;
    let mut samples = 0;
    let mut cancellations = 0;
    let mut unpaired = 0;
    let mut hits = Vec::new();
    let mut square_flags = Vec::new();
    let (mut squares, mut sq_events, mut sq_ord) = (0, 0, 0);
    for s in 1..p {
        let ord = order(p, &h, s);
        all_ord += ord;
        if let Some((d, e)) = events(p, t, s) {
            assert!(e <= 2 * ord, "{name} s={s}, {e} events at order {ord}");
            assert_eq!(d, 2 * k, "{name} s={s} paired signs");
            // The original scaling s = 1/u² covers precisely the nonzero squares twice.
            let preimages = (1..p).filter(|u| s * u * u % p == 1).count();
            let square = (1..p).any(|x| x * x % p == s);
            assert_eq!(preimages, 2 * usize::from(square));
            if square {
                squares += 1;
                sq_events += e;
                sq_ord += ord;
            }
            if e > 0 {
                assert_eq!((e, ord), (2, 1));
                hits.push(s);
                square_flags.push(i64::from(square));
            }
            samples += 1;
            eligible_ord += ord;
            cancellations += d;
            unpaired += e;
        }
    }
    assert_eq!(hits, expected_hits);
    assert!(all_ord + ord0 <= degree);
    assert!(unpaired <= 2 * eligible_ord);
    let list = |xs: &[i64]| xs.iter().map(i64::to_string).collect::<Vec<_>>().join(" ");
    println!("{name},{p},{},{k},{degree},{},{},{samples},{},{cancellations},{unpaired},{eligible_ord},{all_ord},{ord0},{squares},{sq_events},{sq_ord},{},{},{}",
        list(&t),16-k,p-1,16*samples,list(&hits),list(&square_flags),list(&h));
}

fn main() {
    println!("case,p,labels,k,h_degree,degree_bound,nonzero_s,eligible_s,sign_tuples,paired_events,unpaired_events,ord_eligible,ord_nonzero,ord_zero,eligible_squares,unpaired_square_events,ord_eligible_squares,hit_s,hit_is_square,h_ascending");
    check("mixed", 7, [1, 2, 1, 2], 2, &[]);
    check("distinct", 101, [1, 4, 2, 3], 0, &[]);
    // The same mixed labels with four rational nonzero lift pairs.
    check("paired", 101, [1, 2, 1, 2], 2, &[]);
    // Selected as positive tests after screening small fields and labels.
    // Each hit has exactly two opposite signs and multiplicity one.
    check("tiny_hit", 19, [1, 2, 3, 5], 0, &[7]);
    check("distinct_hit", 59, [1, 4, 2, 3], 0, &[13, 27]);
    check("repeated_hit", 101, [1, 1, 2, 3], 0, &[5]);
}

use std::collections::{BTreeMap, BTreeSet};

type Poly = BTreeMap<[u32; 3], u64>;
fn mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}
fn pow(mut a: u64, mut n: u64, p: u64) -> u64 {
    let mut out = 1;
    while n > 0 {
        if n & 1 != 0 {
            out = mul(out, a, p);
        }
        a = mul(a, a, p);
        n >>= 1;
    }
    out
}
fn next(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e3779b97f4a7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}
fn add(u: &Poly, v: &Poly, p: u64) -> Poly {
    let mut r = u.clone();
    for (e, c) in v {
        let a = r.entry(*e).or_insert(0);
        *a = (*a + c) % p;
    }
    r.retain(|_, c| *c != 0);
    r
}
fn scale(u: &Poly, c: u64, p: u64) -> Poly {
    u.iter()
        .filter_map(|(e, a)| {
            let b = mul(*a, c, p);
            (b != 0).then_some((*e, b))
        })
        .collect()
}
fn product(u: &Poly, v: &Poly, p: u64) -> Poly {
    let mut r = Poly::new();
    for (a, x) in u {
        for (b, y) in v {
            let e = [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
            let t = r.entry(e).or_insert(0);
            *t = (*t + mul(*x, *y, p)) % p;
        }
    }
    r.retain(|_, c| *c != 0);
    r
}
fn constant(c: u64) -> Poly {
    [([0, 0, 0], c)].into_iter().collect()
}
fn variable(i: usize) -> Poly {
    let mut e = [0; 3];
    e[i] = 1;
    [(e, 1)].into_iter().collect()
}
fn s3(u: &Poly, v: &Poly, p: u64) -> (Poly, Poly, Poly) {
    let diff = add(u, &scale(v, p - 1, p), p);
    let aa = product(&diff, &diff, p);
    let sum = add(u, v, p);
    let uv = product(u, v, p);
    let inner = add(&uv, &constant(1), p);
    let t = add(&product(&sum, &inner, p), &constant(2), p);
    let bb = scale(&t, p - 2, p);
    let m = add(&uv, &constant(p - 1), p);
    let cc = add(&product(&m, &m, p), &scale(&sum, p - 4, p), p);
    (aa, bb, cc)
}
fn s4(target: u64, p: u64) -> Poly {
    let (a1, b1, c1) = s3(&variable(0), &variable(1), p);
    let (a2, b2, c2) = s3(&variable(2), &constant(target), p);
    let difference = |u: &Poly, v: &Poly| add(u, &scale(v, p - 1, p), p);
    let ac = difference(&product(&a1, &c2, p), &product(&a2, &c1, p));
    let ab = difference(&product(&a1, &b2, p), &product(&a2, &b1, p));
    let bc = difference(&product(&b1, &c2, p), &product(&b2, &c1, p));
    difference(&product(&ac, &ac, p), &product(&ab, &bc, p))
}
fn plus(left: (u64, u64), right: (u64, u64), p: u64) -> Option<(u64, u64)> {
    let (x1, y1) = left;
    let (x2, y2) = right;
    let slope = if x1 == x2 {
        if (y1 + y2) % p == 0 {
            return None;
        }
        mul((3 * mul(x1, x1, p) + 1) % p, pow(2 * y1 % p, p - 2, p), p)
    } else {
        mul((y2 + p - y1) % p, pow((x2 + p - x1) % p, p - 2, p), p)
    };
    let x = (mul(slope, slope, p) + 2 * p - x1 - x2) % p;
    let y = (mul(slope, (x1 + p - x) % p, p) + p - y1) % p;
    Some((x, y))
}
fn main() {
    // Seeds, field list and widths are fixed before generating any output.
    let primes = [4099u64, 8191, 65519, 2147483647, 4294967291];
    let widths = [4usize, 6, 8, 11];
    let seeds = std::env::args().nth(1).map(|path| {
        let input = std::fs::read_to_string(path).expect("read seed manifest");
        let mut seeds = BTreeMap::new();
        let mut unique = BTreeSet::new();
        for line in input.lines().skip(1) {
            let fields: Vec<_> = line.split('\t').collect();
            assert_eq!(fields.len(), 5);
            assert_eq!(fields[2], "0");
            let p: u64 = fields[0].parse().unwrap();
            let width: usize = fields[1].parse().unwrap();
            assert!(fields[4].len() == 64 && fields[4].starts_with(fields[3]));
            let seed = u64::from_str_radix(fields[3], 16).unwrap();
            assert!(primes.contains(&p) && widths.contains(&width));
            assert!(unique.insert(seed), "duplicate seed");
            assert!(seeds.insert((p, width), seed).is_none(), "duplicate cell");
        }
        assert_eq!(seeds.len(), primes.len() * widths.len());
        seeds
    });
    for (pi, &p) in primes.iter().enumerate() {
        for (wi, &width) in widths.iter().enumerate() {
            let seed = seeds.as_ref().map_or_else(
                || 0x0765_4321_0000_0000u64 + (pi as u64) * 100 + wi as u64,
                |s| s[&(p, width)],
            );
            let mut rng = seed;
            let mut points = Vec::new();
            let mut seen = BTreeSet::new();
            while points.len() < width {
                let x = next(&mut rng) % p;
                let rhs = (mul(mul(x, x, p), x, p) + x + 1) % p;
                let y = pow(rhs, (p + 1) / 4, p);
                if mul(y, y, p) == rhs && seen.insert(x) {
                    points.push((x, y));
                }
            }
            let mut selected = None;
            'search: for &a in &points {
                for &b in &points {
                    for &c in &points {
                        if a.0 == b.0 || a.0 == c.0 || b.0 == c.0 {
                            continue;
                        }
                        if let Some(sum) = plus(a, b, p).and_then(|ab| plus(ab, c, p)) {
                            if sum.0 == c.0 {
                                continue;
                            }
                            selected = Some((a, b, c, sum));
                            break 'search;
                        }
                    }
                }
            }
            let (a, b, c, sum) = selected.expect("nonzero sum");
            let poly = s4(sum.0, p);
            let eval = |pt: [u64; 3]| -> u64 {
                poly.iter().fold(0, |a, (e, c)| {
                    (a + mul(
                        *c,
                        mul(
                            mul(pow(pt[0], e[0] as u64, p), pow(pt[1], e[1] as u64, p), p),
                            pow(pt[2], e[2] as u64, p),
                            p,
                        ),
                        p,
                    )) % p
                })
            };
            assert_eq!(eval([a.0, b.0, c.0]), 0);
            let mut roots: Vec<u64> = points.iter().map(|pt| pt.0).collect();
            roots.sort_unstable();
            let domain = roots
                .iter()
                .map(u64::to_string)
                .collect::<Vec<_>>()
                .join(",");
            let terms = poly
                .iter()
                .map(|(e, c)| format!("{},{},{}:{c}", e[0], e[1], e[2]))
                .collect::<Vec<_>>()
                .join(";");
            println!("{seed}\tfresh\t{p}\t{domain};{domain};{domain}\t{terms}");
        }
    }
}

pub fn polynomial(target: u64, p: u64) -> std::collections::BTreeMap<[u32; 3], u64> {
    s4(target, p)
}
pub fn fixture(p: u64, w: usize) -> (u64, Vec<u64>, std::collections::BTreeMap<[u32; 3], u64>) {
    let mut rng = 0x6a09e667f3bcc909u64 ^ p;
    let mut points = Vec::new();
    let mut seen = std::collections::BTreeSet::new();
    while points.len() < w {
        let x = next(&mut rng) % p;
        let rhs = (mul(mul(x, x, p), x, p) + x + 1) % p;
        let y = pow(rhs, (p + 1) / 4, p);
        if mul(y, y, p) == rhs && seen.insert(x) {
            points.push((x, y));
        }
    }
    let mut chosen = None;
    'find: for &a in &points {
        for &b in &points {
            for &c in &points {
                if a.0 == b.0 || a.0 == c.0 || b.0 == c.0 {
                    continue;
                }
                if let Some(sum) = plus(a, b, p).and_then(|ab| plus(ab, c, p)) {
                    if sum.0 != a.0 && sum.0 != b.0 && sum.0 != c.0 {
                        chosen = Some(sum.0);
                        break 'find;
                    }
                }
            }
        }
    }
    let target = chosen.expect("planted point");
    let poly = s4(target, p);
    let mut roots = points.iter().map(|pt| pt.0).collect::<Vec<_>>();
    roots.sort_unstable();
    (target, roots, poly)
}

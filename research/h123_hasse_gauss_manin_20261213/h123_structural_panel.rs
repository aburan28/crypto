//! Structural public-toy curve panel selection.

use std::collections::BTreeSet;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    trace: i64,
    j: u64,
    g: Point,
}

const EXCLUDED: &[(u64, u64, u64, u64, u64)] = &[
    (107, 1, 25, 127, 65),
    (197, 1, 28, 211, 176),
    (211, 1, 148, 197, 123),
    (241, 1, 57, 257, 135),
    (211, 2, 24, 197, 98),
    (241, 2, 4, 257, 61),
];

fn add_mod(x: u64, y: u64, p: u64) -> u64 {
    ((x as u128 + y as u128) % p as u128) as u64
}

fn sub_mod(x: u64, y: u64, p: u64) -> u64 {
    ((x as u128 + p as u128 - y as u128) % p as u128) as u64
}

fn mul_mod(x: u64, y: u64, p: u64) -> u64 {
    ((x as u128 * y as u128) % p as u128) as u64
}

fn pow_mod(mut x: u64, mut exponent: u64, p: u64) -> u64 {
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = mul_mod(result, x, p);
        }
        exponent >>= 1;
        x = mul_mod(x, x, p);
    }
    result
}

fn is_prime(value: u64) -> bool {
    if value < 2 || value % 2 == 0 {
        return value == 2;
    }
    let mut divisor = 3;
    while divisor * divisor <= value {
        if value % divisor == 0 {
            return false;
        }
        divisor += 2;
    }
    true
}

fn nonsingular(p: u64, a: u64, b: u64) -> bool {
    add_mod(
        mul_mod(4, mul_mod(mul_mod(a, a, p), a, p), p),
        mul_mod(27, mul_mod(b, b, p), p),
        p,
    ) != 0
}

fn rhs(p: u64, a: u64, b: u64, x: u64) -> u64 {
    add_mod(
        add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
        b,
        p,
    )
}

fn affine_points(p: u64, a: u64, b: u64) -> Vec<Point> {
    let mut points = Vec::new();
    for x in 0..p {
        let value = rhs(p, a, b, x);
        for y in 0..p {
            if mul_mod(y, y, p) == value {
                points.push(Point::Affine(x, y));
            }
        }
    }
    points
}

fn inverse(x: u64, p: u64) -> u64 {
    assert_ne!(x, 0);
    pow_mod(x, p - 2, p)
}

fn point_add(p: u64, a: u64, left: Point, right: Point) -> Point {
    match (left, right) {
        (Point::Infinity, other) | (other, Point::Infinity) => other,
        (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
            if x1 == x2 && add_mod(y1, y2, p) == 0 {
                return Point::Infinity;
            }
            let slope = if x1 == x2 {
                mul_mod(
                    add_mod(mul_mod(3, mul_mod(x1, x1, p), p), a, p),
                    inverse(mul_mod(2, y1, p), p),
                    p,
                )
            } else {
                mul_mod(sub_mod(y2, y1, p), inverse(sub_mod(x2, x1, p), p), p)
            };
            let x3 = sub_mod(sub_mod(mul_mod(slope, slope, p), x1, p), x2, p);
            let y3 = sub_mod(mul_mod(slope, sub_mod(x1, x3, p), p), y1, p);
            Point::Affine(x3, y3)
        }
    }
}

fn scalar_mul(p: u64, a: u64, mut scalar: u64, mut point: Point) -> Point {
    let mut result = Point::Infinity;
    while scalar != 0 {
        if scalar & 1 == 1 {
            result = point_add(p, a, result, point);
        }
        scalar >>= 1;
        point = point_add(p, a, point, point);
    }
    result
}

fn invariant_j(p: u64, a: u64, b: u64) -> u64 {
    let left = mul_mod(4, mul_mod(mul_mod(a, a, p), a, p), p);
    let right = mul_mod(27, mul_mod(b, b, p), p);
    mul_mod(
        mul_mod(1728 % p, left, p),
        inverse(add_mod(left, right, p), p),
        p,
    )
}

fn select() -> Vec<Curve> {
    let mut result = Vec::new();
    let mut orders = BTreeSet::new();
    let mut traces = BTreeSet::new();
    let mut invariants = BTreeSet::new();
    for p in 71..=251 {
        if p % 4 != 3 || !is_prime(p) {
            continue;
        }
        'models: for a in 1..p {
            for b in 1..p {
                if !nonsingular(p, a, b) {
                    continue;
                }
                let points = affine_points(p, a, b);
                let r = points.len() as u64 + 1;
                if r == p || !is_prime(r) {
                    continue;
                }
                let trace = p as i64 + 1 - r as i64;
                let j = invariant_j(p, a, b);
                if EXCLUDED.contains(&(p, a, b, r, j)) {
                    continue;
                }
                if orders.contains(&r) || traces.contains(&trace) || invariants.contains(&j) {
                    continue;
                }
                let g = points[0];
                assert_eq!(scalar_mul(p, a, r, g), Point::Infinity);
                result.push(Curve {
                    p,
                    a,
                    b,
                    r,
                    trace,
                    j,
                    g,
                });
                orders.insert(r);
                traces.insert(trace);
                invariants.insert(j);
                break 'models;
            }
        }
        if result.len() == 6 {
            break;
        }
    }
    assert_eq!(result.len(), 6);
    result
}

fn render(curves: &[Curve]) -> String {
    let target_count: u64 = curves.iter().map(|curve| curve.r - 1).sum();
    let mut text = String::from(
        "{\n  \"schema\": \"isogeny-labs/h123-structural-panel/v1\",\n  \"curves\": [\n",
    );
    for (index, curve) in curves.iter().enumerate() {
        let Point::Affine(gx, gy) = curve.g else {
            unreachable!()
        };
        let comma = if index + 1 == curves.len() { "" } else { "," };
        text.push_str(&format!(
            "    {{\"p\":{},\"a\":{},\"b\":{},\"r\":{},\"trace\":{},\"j\":{},\"gx\":{},\"gy\":{}}}{}\n",
            curve.p, curve.a, curve.b, curve.r, curve.trace, curve.j, gx, gy, comma
        ));
    }
    text.push_str(&format!(
        "  ],\n  \"target_count\": {},\n  \"negation_pair_count\": {}\n}}\n",
        target_count,
        target_count / 2
    ));
    text
}

fn main() {
    println!("{}", render(&select()).trim_end());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arithmetic_and_group_controls() {
        assert!(is_prime(71));
        assert!(!is_prime(77));
        assert_eq!(affine_points(5, 2, 1).len() + 1, 7);
        assert_eq!(scalar_mul(5, 2, 7, Point::Affine(0, 1)), Point::Infinity);
    }

    #[test]
    fn selection_is_stable() {
        let curves = select();
        assert_eq!(curves.len(), 6);
        assert!(curves.windows(2).all(|window| window[0].p < window[1].p));
    }
}

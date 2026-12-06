//! Exact, deliberately exhaustive control for QUARTIC_LEAD.md.
//! Run: rustc -O -D warnings control.rs -o /tmp/m61-quartic-control && /tmp/m61-quartic-control

use std::collections::HashSet;

const P: u64 = 8191;
const ALPHA: u64 = P - 3;
const BETA: u64 = 40;

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
struct Point {
    x: u64,
    y: u64,
}

fn add(a: u64, b: u64) -> u64 {
    (a + b) % P
}

fn sub(a: u64, b: u64) -> u64 {
    (a + P - b) % P
}

fn mul(a: u64, b: u64) -> u64 {
    a * b % P
}

fn power(mut a: u64, mut n: u64) -> u64 {
    let mut out = 1;
    while n > 0 {
        if n & 1 == 1 {
            out = mul(out, a);
        }
        a = mul(a, a);
        n >>= 1;
    }
    out
}

fn rhs(x: u64) -> u64 {
    add(add(mul(mul(x, x), x), mul(ALPHA, x)), BETA)
}

fn on_curve(q: Point) -> bool {
    mul(q.y, q.y) == rhs(q.x)
}

fn point_add(a: Option<Point>, b: Option<Point>) -> Option<Point> {
    let (Some(a), Some(b)) = (a, b) else {
        return a.or(b);
    };
    if a.x == b.x && add(a.y, b.y) == 0 {
        return None;
    }
    let slope = if a.x == b.x {
        mul(add(mul(3, mul(a.x, a.x)), ALPHA), power(mul(2, a.y), P - 2))
    } else {
        mul(sub(b.y, a.y), power(sub(b.x, a.x), P - 2))
    };
    let x = sub(sub(mul(slope, slope), a.x), b.x);
    let y = sub(mul(slope, sub(a.x, x)), a.y);
    let out = Point { x, y };
    assert!(on_curve(out));
    Some(out)
}

fn sum(points: &[Point]) -> Option<Point> {
    points
        .iter()
        .copied()
        .fold(None, |acc, point| point_add(acc, Some(point)))
}

fn dickson_8(x: u64) -> u64 {
    let mut d = x;
    for _ in 0..3 {
        d = sub(mul(d, d), 2);
    }
    d
}

fn quartic_eval(q: &[u64; 4], x: u64) -> u64 {
    add(
        mul(add(mul(add(mul(add(x, q[3]), x), q[2]), x), q[1]), x),
        q[0],
    )
}

fn square_mod_quartic(u: &[u64; 4], q: &[u64; 4]) -> [u64; 4] {
    let mut product = [0; 7];
    for i in 0..4 {
        for j in 0..4 {
            product[i + j] = add(product[i + j], mul(u[i], u[j]));
        }
    }
    for k in (4..=6).rev() {
        let c = product[k];
        for (j, coeff) in q.iter().enumerate() {
            product[k - 4 + j] = sub(product[k - 4 + j], mul(c, *coeff));
        }
        product[k] = 0;
    }
    [product[0], product[1], product[2], product[3]]
}

fn main() {
    let roots: Vec<u64> = (0..P).filter(|x| dickson_8(*x) == 0).collect();
    assert_eq!(roots.len(), 8);
    let mut base = Vec::<[Point; 2]>::new();
    for x in &roots {
        let value = rhs(*x);
        if value != 0 && power(value, (P - 1) / 2) == 1 {
            let y = power(value, (P + 1) / 4);
            assert_eq!(mul(y, y), value);
            base.push([
                Point { x: *x, y },
                Point {
                    x: *x,
                    y: sub(0, y),
                },
            ]);
        }
    }
    assert_eq!(base.len(), 5);

    let planted = [
        Point { x: 1294, y: 6577 },
        Point { x: 1594, y: 284 },
        Point { x: 2037, y: 7148 },
        Point { x: 6897, y: 4981 },
    ];
    for point in planted {
        assert!(base.iter().flatten().any(|candidate| *candidate == point));
    }
    let target = Point { x: 5653, y: 7768 };
    assert_eq!(sum(&planted), Some(target));
    assert!(!roots.contains(&target.x));
    let missing = Point { x: 0, y: 2791 };
    assert!(on_curve(missing));

    // Truth set: every four-column choice and all 16 choices of ordinates.
    let mut four_sums = HashSet::new();
    let mut tuples = 0;
    for i in 0..base.len() {
        for j in i + 1..base.len() {
            for k in j + 1..base.len() {
                for l in k + 1..base.len() {
                    for signs in 0..16 {
                        let points = [
                            base[i][signs & 1],
                            base[j][(signs >> 1) & 1],
                            base[k][(signs >> 2) & 1],
                            base[l][(signs >> 3) & 1],
                        ];
                        four_sums.insert(sum(&points));
                        tuples += 1;
                    }
                }
            }
        }
    }
    assert_eq!(tuples, 80);
    assert_eq!(four_sums.len(), 80);
    assert!(four_sums.contains(&Some(target)));
    assert!(!four_sums.contains(&Some(missing)));
    assert!(!four_sums.contains(&Some(Point {
        x: 0,
        y: sub(0, missing.y)
    })));

    // Independent polynomial-side replay of the hyperplane and Dickson quotient.
    let (a, b, c, v) = (1557, 1926, 6294, 7501);
    let (r, s) = (target.x, target.y);
    assert_eq!(c, sub(mul(s, add(r, v)), add(mul(a, mul(r, r)), mul(b, r))));
    let poly_a = |x| add(add(mul(a, mul(x, x)), mul(b, x)), c);
    let section = |point: Point| add(poly_a(point.x), mul(point.y, add(point.x, v)));
    for point in planted {
        assert_eq!(section(point), 0);
    }
    assert_eq!(section(Point { x: r, y: sub(0, s) }), 0);
    let q3 = sub(add(r, mul(2, v)), mul(a, a));
    let q2 = sub(add(add(mul(r, q3), mul(v, v)), ALPHA), mul(2, mul(a, b)));
    let q1 = sub(
        sub(add(add(mul(r, q2), mul(2, mul(ALPHA, v))), BETA), mul(b, b)),
        mul(2, mul(a, c)),
    );
    let q0 = sub(
        add(add(mul(r, q1), mul(ALPHA, mul(v, v))), mul(2, mul(BETA, v))),
        mul(2, mul(b, c)),
    );
    let q = [q0, q1, q2, q3];
    assert_eq!(q, [3223, 883, P - 130, P - 3631]);
    let q_roots: Vec<u64> = roots
        .iter()
        .copied()
        .filter(|x| quartic_eval(&q, *x) == 0)
        .collect();
    assert_eq!(q_roots.len(), 4);
    for point in planted {
        assert!(q_roots.contains(&point.x));
        assert_ne!(add(point.x, v), 0);
        assert_eq!(
            point.y,
            mul(sub(0, poly_a(point.x)), power(add(point.x, v), P - 2))
        );
    }
    let mut residue = [0, 1, 0, 0];
    for _ in 0..3 {
        residue = square_mod_quartic(&residue, &q);
        residue[0] = sub(residue[0], 2);
    }
    assert_eq!(residue, [0; 4]);

    println!(
        "CONTROL_OK p={P} dickson_degree=8 roots={} rational_columns={} tuples={tuples} distinct_targets={} planted=1 miss=1 quartic_roots={} remainder_zero=1",
        roots.len(),
        base.len(),
        four_sums.len(),
        q_roots.len()
    );
}

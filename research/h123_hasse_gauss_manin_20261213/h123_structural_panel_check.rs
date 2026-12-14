use std::{collections::BTreeSet, env, fs};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Point {
    O,
    A(i64, i64),
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Row {
    p: i64,
    a: i64,
    b: i64,
    r: i64,
    trace: i64,
    j: i64,
    gx: i64,
    gy: i64,
}

const EXCLUDED: &[(i64, i64, i64, i64, i64)] = &[
    (107, 1, 25, 127, 65),
    (197, 1, 28, 211, 176),
    (211, 1, 148, 197, 123),
    (241, 1, 57, 257, 135),
    (211, 2, 24, 197, 98),
    (241, 2, 4, 257, 61),
];

fn modulo(x: i128, p: i64) -> i64 {
    x.rem_euclid(p as i128) as i64
}

fn power(mut x: i64, mut n: i64, p: i64) -> i64 {
    let mut z = 1;
    while n > 0 {
        if n & 1 == 1 {
            z = modulo(z as i128 * x as i128, p);
        }
        n >>= 1;
        x = modulo(x as i128 * x as i128, p);
    }
    z
}

fn prime(n: i64) -> bool {
    if n < 2 {
        return false;
    }
    for d in 2..=((n as f64).sqrt() as i64) {
        if n % d == 0 {
            return n == d;
        }
    }
    true
}

fn add(p: i64, a: i64, s: Point, t: Point) -> Point {
    match (s, t) {
        (Point::O, q) | (q, Point::O) => q,
        (Point::A(x1, y1), Point::A(x2, y2)) => {
            if x1 == x2 && modulo((y1 + y2) as i128, p) == 0 {
                return Point::O;
            }
            let m = if x1 == x2 {
                modulo(
                    (3 * x1 * x1 + a) as i128 * power(2 * y1, p - 2, p) as i128,
                    p,
                )
            } else {
                modulo(
                    (y2 - y1) as i128 * power(modulo((x2 - x1) as i128, p), p - 2, p) as i128,
                    p,
                )
            };
            let x3 = modulo((m * m - x1 - x2) as i128, p);
            Point::A(x3, modulo((m * (x1 - x3) - y1) as i128, p))
        }
    }
}

fn times(p: i64, a: i64, mut n: i64, mut q: Point) -> Point {
    let mut z = Point::O;
    while n > 0 {
        if n & 1 == 1 {
            z = add(p, a, z, q);
        }
        n >>= 1;
        q = add(p, a, q, q);
    }
    z
}

fn value(line: &str, key: &str) -> i64 {
    let marker = format!("\"{key}\":");
    let tail = line
        .split_once(&marker)
        .unwrap_or_else(|| panic!("missing {key}"))
        .1;
    tail.split(|c: char| c == ',' || c == '}')
        .next()
        .unwrap()
        .trim()
        .parse()
        .unwrap()
}

fn parse_row(line: &str) -> Row {
    Row {
        p: value(line, "p"),
        a: value(line, "a"),
        b: value(line, "b"),
        r: value(line, "r"),
        trace: value(line, "trace"),
        j: value(line, "j"),
        gx: value(line, "gx"),
        gy: value(line, "gy"),
    }
}

fn curve_data(p: i64, a: i64, b: i64) -> Option<(i64, i64, i64, i64)> {
    if modulo((4 * a * a * a + 27 * b * b) as i128, p) == 0 {
        return None;
    }
    let mut count = 1_i64;
    let mut least = None;
    for x in 0..p {
        for y in 0..p {
            if modulo((y * y - x * x * x - a * x - b) as i128, p) == 0 {
                count += 1;
                if least.is_none() {
                    least = Some((x, y));
                }
            }
        }
    }
    let (gx, gy) = least.expect("prime-order curve has affine points");
    Some((count, gx, gy, p + 1 - count))
}

fn invariant(p: i64, a: i64, b: i64) -> i64 {
    let left = modulo((4 * a * a * a) as i128, p);
    let right = modulo((27 * b * b) as i128, p);
    modulo(
        1728_i128 * left as i128 * power(modulo((left + right) as i128, p), p - 2, p) as i128,
        p,
    )
}

fn independent_selection() -> Vec<Row> {
    let mut selected = Vec::new();
    let mut orders = BTreeSet::new();
    let mut traces = BTreeSet::new();
    let mut invariants = BTreeSet::new();
    for p in 71..=251 {
        if p % 4 != 3 || !prime(p) {
            continue;
        }
        'models: for a in 1..p {
            for b in 1..p {
                let Some((r, gx, gy, trace)) = curve_data(p, a, b) else {
                    continue;
                };
                if r == p || !prime(r) {
                    continue;
                }
                let j = invariant(p, a, b);
                if EXCLUDED.contains(&(p, a, b, r, j)) {
                    continue;
                }
                if orders.contains(&r) || traces.contains(&trace) || invariants.contains(&j) {
                    continue;
                }
                selected.push(Row {
                    p,
                    a,
                    b,
                    r,
                    trace,
                    j,
                    gx,
                    gy,
                });
                orders.insert(r);
                traces.insert(trace);
                invariants.insert(j);
                break 'models;
            }
        }
        if selected.len() == 6 {
            break;
        }
    }
    selected
}

fn main() {
    let args: Vec<String> = env::args().collect();
    assert_eq!(args.len(), 3, "usage: checker PANEL SELECTOR_SOURCE");
    let text = fs::read_to_string(&args[1]).unwrap();
    assert!(text.contains("\"schema\": \"isogeny-labs/h123-structural-panel/v1\""));
    let source = fs::read_to_string(&args[2]).unwrap().to_lowercase();
    for forbidden in [
        "hasse",
        "gauss",
        "deformation",
        "jet",
        "scalar label",
        "legendre",
    ] {
        assert!(
            !source.contains(forbidden),
            "forbidden selector token: {forbidden}"
        );
    }
    let rows: Vec<_> = text
        .lines()
        .filter(|line| line.trim_start().starts_with("{\"p\":"))
        .map(parse_row)
        .collect();
    assert_eq!(rows, independent_selection());

    let mut ps = BTreeSet::new();
    let mut rs = BTreeSet::new();
    let mut ts = BTreeSet::new();
    let mut js = BTreeSet::new();
    let mut targets = 0_i64;
    for row in rows {
        assert!(row.a >= 1 && row.a < row.p && row.b >= 1 && row.b < row.p);
        assert!(prime(row.p) && row.p >= 71 && row.p <= 251 && row.p % 4 == 3);
        assert!(prime(row.r) && row.r != row.p);
        assert!(!EXCLUDED.contains(&(row.p, row.a, row.b, row.r, row.j)));
        let (count, gx, gy, trace) = curve_data(row.p, row.a, row.b).unwrap();
        assert_eq!(count, row.r);
        assert_eq!(trace, row.trace);
        assert_eq!((gx, gy), (row.gx, row.gy));
        assert_eq!(
            times(row.p, row.a, row.r, Point::A(row.gx, row.gy)),
            Point::O
        );
        assert_eq!(row.j, invariant(row.p, row.a, row.b));
        assert!(ps.insert(row.p) && rs.insert(row.r) && ts.insert(row.trace) && js.insert(row.j));
        targets += row.r - 1;
    }
    assert_eq!(
        value(
            text.lines()
                .find(|line| line.contains("target_count"))
                .unwrap(),
            "target_count"
        ),
        targets
    );
    assert_eq!(
        value(
            text.lines()
                .find(|line| line.contains("negation_pair_count"))
                .unwrap(),
            "negation_pair_count"
        ),
        targets / 2
    );
    println!(
        "H123 structural panel checker PASS curves=6 targets={targets} pairs={}",
        targets / 2
    );
}

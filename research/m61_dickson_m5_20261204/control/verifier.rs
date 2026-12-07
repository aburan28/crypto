//! Independent verifier for the frozen five-column supplied-section controls.
//! Uses an x scan, Jacobian group law, and a direct leaf-root quintic product.
//! It never treats a supplied section or exhaustive validation as a search oracle.

use std::collections::BTreeSet;
use std::convert::TryInto;
use std::env;
use std::fs;

const HEADER: &str = "schema\tid\tp\tB\tr\ts\tverdict\tL\ttruth_count\ttuples_checked\torder\tseed_a\tseed_trials\troot_add\troot_mul\troot_inv\ttruth_add\ttruth_mul\ttruth_inv\ttruth_group_calls\tsection_add\tsection_mul\tsection_inv\tquotient_add\tquotient_mul\tquotient_inv\tb\tc\td\tu\tv\tq0\tq1\tq2\tq3\tq4\tq5\tleaves";

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
struct Point {
    x: u64,
    y: u64,
}

#[derive(Clone, Copy)]
struct Jacobian {
    x: u64,
    y: u64,
    z: u64,
}

#[derive(Clone, Copy)]
struct Case {
    id: &'static str,
    p: u64,
    b_degree: u64,
    target: Point,
    verdict: &'static str,
    columns: usize,
    order: u64,
    tuples: u64,
    support: usize,
    section: Option<[u64; 5]>, // b,c,d,u,v
    quintic: Option<[u64; 6]>, // low to high
}

const CASES: [Case; 8] = [
    Case {
        id: "p8191_b8_pos",
        p: 8191,
        b_degree: 8,
        target: Point { x: 7706, y: 1806 },
        verdict: "planted",
        columns: 5,
        order: 8024,
        tuples: 32,
        support: 32,
        section: Some([6050, 2776, 8012, 7992, 5988]),
        quintic: Some([6379, 7324, 5307, 2839, 4778, 1]),
    },
    Case {
        id: "p8191_b8_miss",
        p: 8191,
        b_degree: 8,
        target: Point { x: 0, y: 2791 },
        verdict: "absent",
        columns: 5,
        order: 8024,
        tuples: 32,
        support: 32,
        section: None,
        quintic: None,
    },
    Case {
        id: "p8191_b16_pos",
        p: 8191,
        b_degree: 16,
        target: Point { x: 1283, y: 3333 },
        verdict: "planted",
        columns: 9,
        order: 8024,
        tuples: 4032,
        support: 3488,
        section: Some([6441, 139, 4339, 962, 2815]),
        quintic: Some([3299, 2009, 5673, 1727, 6113, 1]),
    },
    Case {
        id: "p8191_b16_miss",
        p: 8191,
        b_degree: 16,
        target: Point { x: 1, y: 1857 },
        verdict: "absent",
        columns: 9,
        order: 8024,
        tuples: 4032,
        support: 3488,
        section: None,
        quintic: None,
    },
    Case {
        id: "p131071_b16_pos",
        p: 131071,
        b_degree: 16,
        target: Point { x: 79498, y: 55590 },
        verdict: "planted",
        columns: 8,
        order: 131017,
        tuples: 1792,
        support: 1792,
        section: Some([3902, 30434, 17630, 74616, 1969]),
        quintic: Some([72722, 53001, 73984, 47287, 42713, 1]),
    },
    Case {
        id: "p131071_b16_miss",
        p: 131071,
        b_degree: 16,
        target: Point { x: 0, y: 81538 },
        verdict: "absent",
        columns: 8,
        order: 131017,
        tuples: 1792,
        support: 1792,
        section: None,
        quintic: None,
    },
    Case {
        id: "p131071_b32_pos",
        p: 131071,
        b_degree: 32,
        target: Point {
            x: 48707,
            y: 113968,
        },
        verdict: "planted",
        columns: 11,
        order: 131017,
        tuples: 14784,
        support: 14370,
        section: Some([123778, 16699, 91794, 37669, 126385]),
        quintic: Some([37635, 50197, 121698, 63163, 55206, 1]),
    },
    Case {
        id: "p131071_b32_miss",
        p: 131071,
        b_degree: 32,
        target: Point { x: 0, y: 81538 },
        verdict: "absent",
        columns: 11,
        order: 131017,
        tuples: 14784,
        support: 14370,
        section: None,
        quintic: None,
    },
];

fn plus(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 + b as u128) % p as u128) as u64
}
fn minus(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}
fn times(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}
fn power(mut a: u64, mut n: u64, p: u64) -> u64 {
    let mut v = 1;
    while n != 0 {
        if n & 1 != 0 {
            v = times(v, a, p);
        }
        a = times(a, a, p);
        n >>= 1;
    }
    v
}
fn inverse(a: u64, p: u64) -> Result<u64, String> {
    if a == 0 {
        return Err("noninvertible field element".into());
    }
    Ok(power(a, p - 2, p))
}
fn neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}
fn rhs(x: u64, p: u64) -> u64 {
    plus(minus(times(times(x, x, p), x, p), times(3, x, p), p), 40, p)
}
fn on_curve(pt: Point, p: u64) -> bool {
    times(pt.y, pt.y, p) == rhs(pt.x, p)
}
fn dickson(mut x: u64, mut degree: u64, p: u64) -> u64 {
    while degree > 1 {
        x = minus(times(x, x, p), 2, p);
        degree >>= 1;
    }
    x
}

fn jac_add(a: Option<Jacobian>, b: Option<Jacobian>, p: u64) -> Option<Jacobian> {
    let (a, b) = match (a, b) {
        (None, other) => return other,
        (other, None) => return other,
        (Some(a), Some(b)) => (a, b),
    };
    let za2 = times(a.z, a.z, p);
    let zb2 = times(b.z, b.z, p);
    let ua = times(a.x, zb2, p);
    let ub = times(b.x, za2, p);
    let sa = times(a.y, times(zb2, b.z, p), p);
    let sb = times(b.y, times(za2, a.z, p), p);
    if ua == ub {
        if sa != sb || a.y == 0 {
            return None;
        }
        let yy = times(a.y, a.y, p);
        let yyyy = times(yy, yy, p);
        let m = minus(
            times(3, times(a.x, a.x, p), p),
            times(3, times(za2, za2, p), p),
            p,
        );
        let s = times(4, times(a.x, yy, p), p);
        let x = minus(times(m, m, p), times(2, s, p), p);
        let y = minus(times(m, minus(s, x, p), p), times(8, yyyy, p), p);
        let z = times(2, times(a.y, a.z, p), p);
        return Some(Jacobian { x, y, z });
    }
    let h = minus(ub, ua, p);
    let rr = minus(sb, sa, p);
    let hh = times(h, h, p);
    let hhh = times(hh, h, p);
    let x = minus(
        minus(times(rr, rr, p), hhh, p),
        times(2, times(ua, hh, p), p),
        p,
    );
    let y = minus(
        times(rr, minus(times(ua, hh, p), x, p), p),
        times(sa, hhh, p),
        p,
    );
    let z = times(h, times(a.z, b.z, p), p);
    Some(Jacobian { x, y, z })
}
fn affine(j: Option<Jacobian>, p: u64) -> Result<Option<Point>, String> {
    let Some(j) = j else {
        return Ok(None);
    };
    let iz = inverse(j.z, p)?;
    let iz2 = times(iz, iz, p);
    Ok(Some(Point {
        x: times(j.x, iz2, p),
        y: times(j.y, times(iz2, iz, p), p),
    }))
}
fn sum_points(points: &[Point], p: u64) -> Result<Option<Point>, String> {
    let mut acc = None;
    for pt in points {
        acc = jac_add(
            acc,
            Some(Jacobian {
                x: pt.x,
                y: pt.y,
                z: 1,
            }),
            p,
        );
    }
    affine(acc, p)
}

struct Census {
    columns: Vec<Point>,
    order: u64,
    roots: u64,
}
fn scan_base(p: u64, degree: u64) -> Result<Census, String> {
    let mut columns = Vec::new();
    let mut roots = 0;
    let mut order = 1; // point at infinity
    for x in 0..p {
        let is_root = dickson(x, degree, p) == 0;
        if is_root {
            roots += 1;
        }
        let f = rhs(x, p);
        if f == 0 {
            order += 1;
            if is_root {
                columns.push(Point { x, y: 0 });
            }
        } else if power(f, (p - 1) / 2, p) == 1 {
            order += 2;
            if is_root {
                let mut y = power(f, (p + 1) / 4, p);
                if times(y, y, p) != f {
                    return Err("square-root replay failed".into());
                }
                y = y.min(p - y);
                columns.push(Point { x, y });
            }
        }
    }
    Ok(Census {
        columns,
        order,
        roots,
    })
}

struct Truth {
    count: u64,
    checked: u64,
    support: usize,
}
fn truth(columns: &[Point], target: Point, p: u64) -> Result<Truth, String> {
    let mut count = 0;
    let mut checked = 0;
    let mut support = BTreeSet::new();
    let n = columns.len();
    for a in 0..n {
        for b in (a + 1)..n {
            for c in (b + 1)..n {
                for d in (c + 1)..n {
                    for e in (d + 1)..n {
                        let indices = [a, b, c, d, e];
                        for signs in 0..32u32 {
                            let mut pts = [Point { x: 0, y: 0 }; 5];
                            for j in 0..5 {
                                let col = columns[indices[j]];
                                pts[j] = Point {
                                    x: col.x,
                                    y: if signs & (1 << j) == 0 {
                                        col.y
                                    } else {
                                        neg(col.y, p)
                                    },
                                };
                            }
                            let sum = sum_points(&pts, p)?;
                            checked += 1;
                            if sum == Some(target) {
                                count += 1;
                            }
                            if let Some(sum) = sum {
                                support.insert(sum);
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(Truth {
        count,
        checked,
        support: support.len(),
    })
}

fn direct_quintic(leaves: &[Point; 5], p: u64) -> [u64; 6] {
    let mut q = [0; 6];
    q[0] = 1;
    let mut degree = 0;
    for pt in leaves {
        let mut next = [0; 6];
        for j in 0..=degree {
            next[j] = minus(next[j], times(q[j], pt.x, p), p);
            next[j + 1] = plus(next[j + 1], q[j], p);
        }
        q = next;
        degree += 1;
    }
    q
}
fn quotient_product(a: &[u64; 5], b: &[u64; 5], q: &[u64; 6], p: u64) -> [u64; 5] {
    let mut tmp = [0; 9];
    for i in 0..5 {
        for j in 0..5 {
            tmp[i + j] = plus(tmp[i + j], times(a[i], b[j], p), p);
        }
    }
    for k in (5..=8).rev() {
        let lead = tmp[k];
        for j in 0..5 {
            tmp[k - 5 + j] = minus(tmp[k - 5 + j], times(lead, q[j], p), p);
        }
        tmp[k] = 0;
    }
    [tmp[0], tmp[1], tmp[2], tmp[3], tmp[4]]
}
fn dickson_remainder(degree: u64, q: &[u64; 6], p: u64) -> [u64; 5] {
    let mut x = [0, 1, 0, 0, 0];
    let mut n = degree;
    while n > 1 {
        x = quotient_product(&x, &x, q, p);
        x[0] = minus(x[0], 2, p);
        n >>= 1;
    }
    x
}
fn polynomial_at(poly: &[u64], x: u64, p: u64) -> u64 {
    poly.iter()
        .rev()
        .fold(0, |v, c| plus(times(v, x, p), *c, p))
}
fn derivative_at(q: &[u64; 6], x: u64, p: u64) -> u64 {
    let mut value = 0;
    let mut xp = 1;
    for (i, coef) in q.iter().enumerate().skip(1) {
        value = plus(value, times(i as u64, times(*coef, xp, p), p), p);
        xp = times(xp, x, p);
    }
    value
}
fn section_polynomial(params: [u64; 5], p: u64) -> [u64; 7] {
    let [b, c, d, u, v] = params;
    let aa = [d, c, b, 1];
    let bb = [v, u];
    let f = [40, p - 3, 0, 1];
    let mut w = [0; 7];
    for i in 0..4 {
        for j in 0..4 {
            w[i + j] = plus(w[i + j], times(aa[i], aa[j], p), p);
        }
    }
    for i in 0..4 {
        for j in 0..2 {
            for k in 0..2 {
                w[i + j + k] = minus(w[i + j + k], times(f[i], times(bb[j], bb[k], p), p), p);
            }
        }
    }
    w
}
fn target_d(params: [u64; 5], target: Point, p: u64) -> u64 {
    let [b, c, _, u, v] = params;
    let r = target.x;
    let s = target.y;
    let urv = plus(times(u, r, p), v, p);
    minus(
        minus(
            minus(times(s, urv, p), times(times(r, r, p), r, p), p),
            times(b, times(r, r, p), p),
            p,
        ),
        times(c, r, p),
        p,
    )
}
fn section_eval(params: [u64; 5], pt: Point, p: u64) -> u64 {
    let [b, c, d, u, v] = params;
    let a = plus(
        plus(
            plus(
                times(times(pt.x, pt.x, p), pt.x, p),
                times(b, times(pt.x, pt.x, p), p),
                p,
            ),
            times(c, pt.x, p),
            p,
        ),
        d,
        p,
    );
    plus(a, times(plus(times(u, pt.x, p), v, p), pt.y, p), p)
}
fn recover_section(leaves: &[Point; 5], target: Point, p: u64) -> Result<[u64; 5], String> {
    let mut rows = [[0; 6]; 6];
    for (i, pt) in leaves
        .iter()
        .chain(std::iter::once(&Point {
            x: target.x,
            y: neg(target.y, p),
        }))
        .enumerate()
    {
        let x2 = times(pt.x, pt.x, p);
        rows[i] = [
            x2,
            pt.x,
            1,
            times(pt.x, pt.y, p),
            pt.y,
            neg(times(x2, pt.x, p), p),
        ];
    }
    for col in 0..5 {
        let pivot = (col..6)
            .find(|&row| rows[row][col] != 0)
            .ok_or("section equations have deficient rank")?;
        rows.swap(col, pivot);
        let scale = inverse(rows[col][col], p)?;
        for j in col..6 {
            rows[col][j] = times(rows[col][j], scale, p);
        }
        for row in 0..6 {
            if row == col {
                continue;
            }
            let factor = rows[row][col];
            for j in col..6 {
                rows[row][j] = minus(rows[row][j], times(factor, rows[col][j], p), p);
            }
        }
    }
    if rows[5][..5].iter().any(|&v| v != 0) || rows[5][5] != 0 {
        return Err("inconsistent sixth section point".into());
    }
    Ok([rows[0][5], rows[1][5], rows[2][5], rows[3][5], rows[4][5]])
}
fn check_section(
    case: Case,
    leaves: &[Point; 5],
    params: [u64; 5],
    q: [u64; 6],
) -> Result<(), String> {
    let p = case.p;
    if leaves.windows(2).any(|w| w[0].x >= w[1].x) {
        return Err("duplicate or unsorted x column".into());
    }
    if q[5] != 1 {
        return Err("quintic is not monic".into());
    }
    if target_d(params, case.target, p) != params[2] {
        return Err("section misses frozen negative target".into());
    }
    if recover_section(leaves, case.target, p)? != params {
        return Err("section coefficients differ from independent solution".into());
    }
    if section_eval(
        params,
        Point {
            x: case.target.x,
            y: neg(case.target.y, p),
        },
        p,
    ) != 0
    {
        return Err("section does not contain negative target".into());
    }
    for pt in leaves {
        if !on_curve(*pt, p) || dickson(pt.x, case.b_degree, p) != 0 {
            return Err("leaf is outside curve or Dickson base".into());
        }
        if section_eval(params, *pt, p) != 0 {
            return Err("section misses leaf".into());
        }
        let denom = plus(times(params[3], pt.x, p), params[4], p);
        if denom == 0 {
            return Err("zero recovery denominator".into());
        }
        let numerator = plus(
            plus(
                plus(
                    times(times(pt.x, pt.x, p), pt.x, p),
                    times(params[0], times(pt.x, pt.x, p), p),
                    p,
                ),
                times(params[1], pt.x, p),
                p,
            ),
            params[2],
            p,
        );
        if pt.y != times(neg(numerator, p), inverse(denom, p)?, p) {
            return Err("recovered ordinate differs from leaf".into());
        }
    }
    if sum_points(leaves, p)? != Some(case.target) {
        return Err("Jacobian point sum differs from target".into());
    }
    if direct_quintic(leaves, p) != q {
        return Err("direct leaf-root quintic mismatch".into());
    }
    let w = section_polynomial(params, p);
    let mut factored = [0; 7];
    for i in 0..6 {
        factored[i] = minus(factored[i], times(case.target.x, q[i], p), p);
        factored[i + 1] = plus(factored[i + 1], q[i], p);
    }
    if w != factored {
        return Err("section resultant differs from (x-r)Q".into());
    }
    if dickson_remainder(case.b_degree, &q, p) != [0; 5] {
        return Err("Dickson remainder is not zero".into());
    }
    Ok(())
}

fn parse_num(s: &str, name: &str) -> Result<u64, String> {
    s.parse::<u64>()
        .map_err(|_| format!("{name}: invalid decimal integer"))
}
fn parse_point(s: &str, p: u64) -> Result<Point, String> {
    let (x, y) = s.split_once(':').ok_or("leaf needs x:y")?;
    let pt = Point {
        x: parse_num(x, "leaf x")?,
        y: parse_num(y, "leaf y")?,
    };
    if pt.x >= p || pt.y >= p {
        return Err("leaf coordinate not reduced".into());
    }
    Ok(pt)
}
fn parse_leaves(s: &str, p: u64) -> Result<[Point; 5], String> {
    let parts: Vec<_> = s.split(',').collect();
    if parts.len() != 5 {
        return Err("exactly five leaves required".into());
    }
    let mut out = [Point { x: 0, y: 0 }; 5];
    for i in 0..5 {
        out[i] = parse_point(parts[i], p)?;
    }
    Ok(out)
}

fn verify_fields(fields: &[&str]) -> Result<(), String> {
    if fields.len() != 38 {
        return Err(format!("expected 38 fields, got {}", fields.len()));
    }
    if fields[0] != "m5-section/v1" {
        return Err("schema mismatch".into());
    }
    let case = *CASES
        .iter()
        .find(|case| case.id == fields[1])
        .ok_or("unknown fixture id")?;
    for (index, expected, label) in [
        (2, case.p, "p"),
        (3, case.b_degree, "B"),
        (4, case.target.x, "target x"),
        (5, case.target.y, "target y"),
        (7, case.columns as u64, "L"),
        (9, case.tuples, "tuples checked"),
        (10, case.order, "group order"),
    ] {
        if parse_num(fields[index], label)? != expected {
            return Err(format!("{label} differs from frozen fixture"));
        }
    }
    if fields[6] != case.verdict {
        return Err("verdict differs from frozen fixture".into());
    }
    let expected_truth = if case.verdict == "planted" { 1 } else { 0 };
    if parse_num(fields[8], "target truth count")? != expected_truth {
        return Err("target truth count differs from frozen fixture".into());
    }
    let expected_seed = if case.p == 8191 { 4 } else { 5 };
    if parse_num(fields[11], "seed a")? != expected_seed {
        return Err("torus seed differs from protocol".into());
    }
    if parse_num(fields[12], "seed trials")? == 0 {
        return Err("seed was not checked".into());
    }
    for (i, field) in fields.iter().enumerate().take(26).skip(13) {
        field
            .parse::<u128>()
            .map_err(|_| format!("counter column {i} invalid"))?;
    }
    if !on_curve(case.target, case.p) {
        return Err("frozen target is off curve".into());
    }
    if dickson(case.target.x, case.b_degree, case.p) == 0 {
        return Err("target is inside base and needs direct branch".into());
    }
    let census = scan_base(case.p, case.b_degree)?;
    if census.roots != case.b_degree
        || census.columns.len() != case.columns
        || census.order != case.order
    {
        return Err("independent base/order census differs".into());
    }
    if census.columns.iter().any(|pt| pt.y == 0) {
        return Err("fixed panel unexpectedly has y=0".into());
    }
    let exact = truth(&census.columns, case.target, case.p)?;
    if exact.count != expected_truth
        || exact.checked != case.tuples
        || exact.support != case.support
    {
        return Err("Jacobian signed truth differs from frozen expectations".into());
    }
    if case.verdict == "absent" {
        if fields[26..38].iter().any(|field| *field != "-") {
            return Err("absent target carries section or leaves".into());
        }
        return Ok(());
    }
    let mut params = [0; 5];
    for i in 0..5 {
        params[i] = parse_num(fields[26 + i], "section coefficient")?;
        if params[i] >= case.p {
            return Err("section coefficient not reduced".into());
        }
    }
    let mut q = [0; 6];
    for i in 0..6 {
        q[i] = parse_num(fields[31 + i], "quintic coefficient")?;
        if q[i] >= case.p {
            return Err("quintic coefficient not reduced".into());
        }
    }
    let leaves = parse_leaves(fields[37], case.p)?;
    if params != case.section.ok_or("missing frozen section")?
        || q != case.quintic.ok_or("missing frozen quintic")?
    {
        return Err("section or quintic differs from frozen expected geometry".into());
    }
    if leaves != census.columns[..5] {
        return Err("leaves differ from first five canonical base columns".into());
    }
    check_section(case, &leaves, params, q)
}

fn check_file(path: &str) -> Result<(), String> {
    let data = fs::read_to_string(path).map_err(|e| format!("read {path}: {e}"))?;
    let lines: Vec<&str> = data.lines().collect();
    if lines.len() != 2 || lines[0] != HEADER {
        return Err("TSV header or row count mismatch".into());
    }
    let fields: Vec<&str> = lines[1].split('\t').collect();
    verify_fields(&fields)
}

fn control_fields(case: Case) -> Result<Vec<String>, String> {
    let census = scan_base(case.p, case.b_degree)?;
    let mut f = vec![String::new(); 38];
    f[0] = "m5-section/v1".into();
    f[1] = case.id.into();
    for (i, value) in [
        (2, case.p),
        (3, case.b_degree),
        (4, case.target.x),
        (5, case.target.y),
        (7, case.columns as u64),
        (8, if case.verdict == "planted" { 1 } else { 0 }),
        (9, case.tuples),
        (10, case.order),
        (11, if case.p == 8191 { 4 } else { 5 }),
        (12, 1),
    ] {
        f[i] = value.to_string();
    }
    f[6] = case.verdict.into();
    for value in f.iter_mut().take(26).skip(13) {
        *value = "0".into();
    }
    if case.verdict == "planted" {
        let params = case.section.ok_or("expected section missing")?;
        let q = case.quintic.ok_or("expected quintic missing")?;
        for i in 0..5 {
            f[26 + i] = params[i].to_string();
        }
        for i in 0..6 {
            f[31 + i] = q[i].to_string();
        }
        f[37] = census.columns[..5]
            .iter()
            .map(|pt| format!("{}:{}", pt.x, pt.y))
            .collect::<Vec<_>>()
            .join(",");
    } else {
        for value in f.iter_mut().take(38).skip(26) {
            *value = "-".into();
        }
    }
    Ok(f)
}

fn duplicate_control() -> Result<(), String> {
    let p = 8191;
    let leaves = [
        Point { x: 1294, y: 1614 },
        Point { x: 1294, y: 6577 },
        Point { x: 1594, y: 284 },
        Point { x: 2037, y: 1043 },
        Point { x: 6897, y: 3210 },
    ];
    let target = Point { x: 530, y: 2594 };
    if leaves
        .iter()
        .any(|pt| !on_curve(*pt, p) || dickson(pt.x, 8, p) != 0)
        || sum_points(&leaves, p)? != Some(target)
    {
        return Err("duplicate control geometry failed".into());
    }
    let params = [7657, 5576, 7900, 2110, 5454];
    let q = [6848, 7361, 5283, 4941, 3266, 1];
    if direct_quintic(&leaves, p) != q
        || polynomial_at(&q, 1294, p) != 0
        || derivative_at(&q, 1294, p) != 0
    {
        return Err("duplicate quintic replay failed".into());
    }
    if dickson_remainder(8, &q, p) != [1990, 3877, 1470, 6404, 2509] {
        return Err("duplicate Dickson remainder replay failed".into());
    }
    if target_d(params, target, p) != params[2]
        || section_eval(
            params,
            Point {
                x: target.x,
                y: neg(target.y, p),
            },
            p,
        ) != 0
        || leaves.iter().any(|pt| section_eval(params, *pt, p) != 0)
    {
        return Err("duplicate section coefficients fail independent replay".into());
    }
    let mut factored = [0; 7];
    for i in 0..6 {
        factored[i] = minus(factored[i], times(target.x, q[i], p), p);
        factored[i + 1] = plus(factored[i + 1], q[i], p);
    }
    if section_polynomial(params, p) != factored {
        return Err("duplicate section resultant mismatch".into());
    }
    let mut fake = CASES[0];
    fake.target = target;
    if check_section(fake, &leaves, params, q).is_ok() {
        return Err("duplicate x was accepted".into());
    }
    Ok(())
}

fn controls() -> Result<(), String> {
    for case in CASES {
        let owned = control_fields(case)?;
        let borrowed: Vec<&str> = owned.iter().map(String::as_str).collect();
        verify_fields(&borrowed).map_err(|e| format!("{}: {e}", case.id))?;
    }
    duplicate_control()?;
    let census = scan_base(8191, 8)?;
    if dickson(census.columns[0].x, 8, 8191) != 0 {
        return Err("base-target direct branch failed".into());
    }
    let base = control_fields(CASES[0])?;
    let canonical = scan_base(8191, 8)?.columns;
    let leaves: [Point; 5] = canonical[..5]
        .try_into()
        .map_err(|_| "five canonical leaves required")?;
    let mut altered_params = CASES[0].section.ok_or("missing control section")?;
    altered_params[0] = plus(altered_params[0], 1, 8191);
    if check_section(
        CASES[0],
        &leaves,
        altered_params,
        CASES[0].quintic.ok_or("missing control quintic")?,
    )
    .is_ok()
    {
        return Err("direct one-field section mutation was accepted".into());
    }
    for (field, replacement) in [
        (4, "1"),
        (6, "absent"),
        (26, "6051"),
        (31, "6380"),
        (37, "1:1"),
    ] {
        let mut bad = base.clone();
        bad[field] = replacement.into();
        let borrowed: Vec<&str> = bad.iter().map(String::as_str).collect();
        if verify_fields(&borrowed).is_ok() {
            return Err(format!("field {field} mutation was accepted"));
        }
    }
    println!("CONTROL_OK cases=8 planted=4 absent=4 jacobian_truth=8 duplicate_column_rejected=1 base_branch=1 mutations_rejected=5");
    Ok(())
}

fn run() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    match args.as_slice() {
        [_, mode] if mode == "--controls" => controls(),
        [_, mode, path] if mode == "--file" || mode == "--control-file" => {
            check_file(path)?;
            println!("CONTROL_FILE_OK path={path}");
            Ok(())
        }
        _ => Err("usage: verifier --controls | --file PATH".into()),
    }
}
fn main() {
    if let Err(e) = run() {
        eprintln!("VERIFY_REJECT {e}");
        std::process::exit(1);
    }
}

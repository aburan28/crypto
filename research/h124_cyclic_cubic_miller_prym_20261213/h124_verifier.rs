use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Pt {
    O,
    A(u64, u64),
}

#[derive(Clone, Copy)]
struct Spec {
    id: &'static str,
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    g: Pt,
}

const SPECS: [Spec; 5] = [
    Spec {
        id: "h124-fp103-a1-b4-r103",
        p: 103,
        a: 1,
        b: 4,
        r: 103,
        g: Pt::A(0, 2),
    },
    Spec {
        id: "h124-fp109-a1-b32-r101",
        p: 109,
        a: 1,
        b: 32,
        r: 101,
        g: Pt::A(1, 19),
    },
    Spec {
        id: "h124-fp127-a1-b7-r109",
        p: 127,
        a: 1,
        b: 7,
        r: 109,
        g: Pt::A(1, 3),
    },
    Spec {
        id: "h124-fp139-a1-b3-r131",
        p: 139,
        a: 1,
        b: 3,
        r: 131,
        g: Pt::A(1, 12),
    },
    Spec {
        id: "h124-fp151-a1-b3-r167",
        p: 151,
        a: 1,
        b: 3,
        r: 167,
        g: Pt::A(1, 55),
    },
];

fn m(value: i128, p: u64) -> u64 {
    value.rem_euclid(p as i128) as u64
}

fn product(x: u64, y: u64, p: u64) -> u64 {
    ((x as u128 * y as u128) % p as u128) as u64
}

fn power(mut x: u64, mut n: u64, p: u64) -> u64 {
    let mut answer = 1;
    while n != 0 {
        if n & 1 != 0 {
            answer = product(answer, x, p);
        }
        x = product(x, x, p);
        n >>= 1;
    }
    answer
}

fn quotient(x: u64, y: u64, p: u64) -> Result<u64, String> {
    if y == 0 {
        return Err("verifier zero denominator".into());
    }
    Ok(product(x, power(y, p - 2, p), p))
}

fn coordinates(point: Pt) -> Result<(u64, u64), String> {
    if let Pt::A(x, y) = point {
        Ok((x, y))
    } else {
        Err("verifier expected affine point".into())
    }
}

fn lies(point: Pt, s: Spec) -> bool {
    match point {
        Pt::O => true,
        Pt::A(x, y) => {
            product(y, y, s.p)
                == m(
                    x as i128 * x as i128 * x as i128 + s.a as i128 * x as i128 + s.b as i128,
                    s.p,
                )
        }
    }
}

fn plus(left: Pt, right: Pt, s: Spec) -> Result<Pt, String> {
    match (left, right) {
        (Pt::O, point) | (point, Pt::O) => Ok(point),
        (Pt::A(x1, y1), Pt::A(x2, y2)) => {
            if x1 == x2 && m(y1 as i128 + y2 as i128, s.p) == 0 {
                return Ok(Pt::O);
            }
            let slope = if x1 == x2 {
                quotient(
                    m(3 * x1 as i128 * x1 as i128 + s.a as i128, s.p),
                    m(2 * y1 as i128, s.p),
                    s.p,
                )?
            } else {
                quotient(
                    m(y2 as i128 - y1 as i128, s.p),
                    m(x2 as i128 - x1 as i128, s.p),
                    s.p,
                )?
            };
            let x3 = m(slope as i128 * slope as i128 - x1 as i128 - x2 as i128, s.p);
            let y3 = m(slope as i128 * (x1 as i128 - x3 as i128) - y1 as i128, s.p);
            let answer = Pt::A(x3, y3);
            if !lies(answer, s) {
                return Err("verifier group result off curve".into());
            }
            Ok(answer)
        }
    }
}

fn all_affine(s: Spec) -> Vec<Pt> {
    let mut output = Vec::new();
    for x in (0..s.p).rev() {
        let rhs = m(
            x as i128 * x as i128 * x as i128 + s.a as i128 * x as i128 + s.b as i128,
            s.p,
        );
        for y in (0..s.p).rev() {
            if product(y, y, s.p) == rhs {
                output.push(Pt::A(x, y));
            }
        }
    }
    output
}

fn slope_tangent(point: Pt, s: Spec) -> Result<u64, String> {
    let (x, y) = coordinates(point)?;
    quotient(
        m(3 * x as i128 * x as i128 + s.a as i128, s.p),
        m(2 * y as i128, s.p),
        s.p,
    )
}

fn slope_chord(left: Pt, right: Pt, s: Spec) -> Result<u64, String> {
    let (x1, y1) = coordinates(left)?;
    let (x2, y2) = coordinates(right)?;
    quotient(
        m(y2 as i128 - y1 as i128, s.p),
        m(x2 as i128 - x1 as i128, s.p),
        s.p,
    )
}

fn line(point: Pt, base: Pt, slope: u64, s: Spec) -> Result<u64, String> {
    let (x, y) = coordinates(point)?;
    let (xb, yb) = coordinates(base)?;
    Ok(m(
        y as i128 - yb as i128 - slope as i128 * (x as i128 - xb as i128),
        s.p,
    ))
}

fn local_value(point: Pt, q: Pt, q2: Pt, q3: Pt, m1: u64, m2: u64, s: Spec) -> Result<u64, String> {
    let (x, _) = coordinates(point)?;
    let (x2, _) = coordinates(q2)?;
    let (x3, _) = coordinates(q3)?;
    let l1 = line(point, q, m1, s)?;
    let l2 = line(point, q2, m2, s)?;
    let v2 = m(x as i128 - x2 as i128, s.p);
    let v3 = m(x as i128 - x3 as i128, s.p);
    let numerator = product(l1, l2, s.p);
    let denominator = product(v2, v3, s.p);
    if denominator != 0 {
        return quotient(numerator, denominator, s.p);
    }
    if point == q3 || numerator != 0 {
        return Err("verifier unexpected pole/cancellation".into());
    }
    let dy = slope_tangent(point, s)?;
    let derivative_numerator = m(
        (dy as i128 - m1 as i128) * l2 as i128 + l1 as i128 * (dy as i128 - m2 as i128),
        s.p,
    );
    quotient(derivative_numerator, m(v2 as i128 + v3 as i128, s.p), s.p)
}

fn leading(q: Pt, q2: Pt, q3: Pt, m1: u64, m2: u64, s: Spec) -> Result<u64, String> {
    let (x, y) = coordinates(q)?;
    let (x2, _) = coordinates(q2)?;
    let (x3, _) = coordinates(q3)?;
    let quadratic = quotient(
        m(3 * x as i128 - m1 as i128 * m1 as i128, s.p),
        m(2 * y as i128, s.p),
        s.p,
    )?;
    quotient(
        product(quadratic, m(m1 as i128 - m2 as i128, s.p), s.p),
        product(
            m(x as i128 - x2 as i128, s.p),
            m(x as i128 - x3 as i128, s.p),
            s.p,
        ),
        s.p,
    )
}

fn noncube(p: u64) -> u64 {
    (2..p).find(|&x| power(x, (p - 1) / 3, p) != 1).unwrap()
}

fn roots_of_cube(value: u64, p: u64) -> u64 {
    (0..p)
        .filter(|&z| product(product(z, z, p), z, p) == value)
        .count() as u64
}

fn observation(s: Spec, q: Pt) -> Result<([u64; 3], [i64; 3], u8, u8), String> {
    let q2 = plus(q, q, s)?;
    let q3 = plus(q2, q, s)?;
    let m1 = slope_tangent(q, s)?;
    let m2 = slope_chord(q2, q, s)?;
    let aq = leading(q, q2, q3, m1, m2, s)?;
    let nu = noncube(s.p);
    let twists = [1, nu, product(nu, nu, s.p)];
    let mut covers = [2_u64; 3];
    let points = all_affine(s);
    if points.len() as u64 + 1 != s.r {
        return Err("verifier curve census".into());
    }
    for point in points {
        if point == q3 {
            continue;
        }
        let value = if point == q {
            aq
        } else {
            local_value(point, q, q2, q3, m1, m2, s)?
        };
        for j in 0..3 {
            covers[j] += roots_of_cube(product(twists[j], value, s.p), s.p);
        }
    }
    if covers.iter().sum::<u64>() != 3 * s.r {
        return Err("verifier twist sum".into());
    }
    let traces = [
        s.r as i64 - covers[0] as i64,
        s.r as i64 - covers[1] as i64,
        s.r as i64 - covers[2] as i64,
    ];
    let e2 = traces[0] * traces[1] + traces[1] * traces[2] + traces[2] * traces[0];
    let e3 = traces[0] * traces[1] * traces[2];
    Ok((
        covers,
        traces,
        e2.rem_euclid(3) as u8,
        e3.rem_euclid(3) as u8,
    ))
}

fn scaled(s: Spec, q: Pt, u: u64) -> (Spec, Pt) {
    let u2 = product(u, u, s.p);
    let u3 = product(u2, u, s.p);
    let u4 = product(u2, u2, s.p);
    let u6 = product(u3, u3, s.p);
    let map = |point| match point {
        Pt::O => Pt::O,
        Pt::A(x, y) => Pt::A(product(u2, x, s.p), product(u3, y, s.p)),
    };
    (
        Spec {
            id: s.id,
            p: s.p,
            a: product(u4, s.a, s.p),
            b: product(u6, s.b, s.p),
            r: s.r,
            g: map(s.g),
        },
        map(q),
    )
}

fn parse_u64(text: &str) -> Result<u64, String> {
    text.parse().map_err(|_| format!("bad integer {text}"))
}

fn parse_i64(text: &str) -> Result<i64, String> {
    text.parse()
        .map_err(|_| format!("bad signed integer {text}"))
}

fn parse_table(path: &str, width: usize) -> Result<Vec<Vec<String>>, String> {
    let text = fs::read_to_string(path).map_err(|e| e.to_string())?;
    text.lines()
        .skip(1)
        .map(|line| {
            let fields: Vec<String> = line.split('\t').map(str::to_string).collect();
            if fields.len() != width {
                Err("verifier TSV width".into())
            } else {
                Ok(fields)
            }
        })
        .collect()
}

fn verify(features_path: &str, labels_path: &str, costs_path: &str) -> Result<(), String> {
    let features = parse_table(features_path, 12)?;
    let labels = parse_table(labels_path, 3)?;
    let costs = parse_table(costs_path, 9)?;
    if features.len() != labels.len() || features.len() != costs.len() {
        return Err("verifier row-count mismatch".into());
    }
    let feature_map: BTreeMap<&str, &Vec<String>> =
        features.iter().map(|row| (row[0].as_str(), row)).collect();
    let label_map: BTreeMap<&str, &Vec<String>> =
        labels.iter().map(|row| (row[0].as_str(), row)).collect();
    let cost_map: BTreeMap<&str, &Vec<String>> =
        costs.iter().map(|row| (row[0].as_str(), row)).collect();
    if feature_map.len() != features.len()
        || label_map.len() != labels.len()
        || cost_map.len() != costs.len()
    {
        return Err("verifier duplicate id".into());
    }
    let mut expected_ids = BTreeSet::new();
    let mut checked = 0_usize;
    for (curve_index, s) in SPECS.iter().copied().enumerate() {
        let mut q = Pt::O;
        for k in 1..s.r {
            q = plus(q, s.g, s)?;
            let (x, y) = coordinates(q)?;
            let id = format!("c{curve_index}-x{x}-y{y}");
            expected_ids.insert(id.clone());
            let row = *feature_map
                .get(id.as_str())
                .ok_or("verifier missing feature")?;
            if row[1] != s.id || parse_u64(&row[2])? != x || parse_u64(&row[3])? != y {
                return Err("verifier target identity mismatch".into());
            }
            let (covers, traces, e2, e3) = observation(s, q)?;
            for j in 0..3 {
                if parse_u64(&row[4 + j])? != covers[j] || parse_i64(&row[7 + j])? != traces[j] {
                    return Err("verifier cover observation mismatch".into());
                }
            }
            if parse_u64(&row[10])? != e2 as u64 || parse_u64(&row[11])? != e3 as u64 {
                return Err("verifier symmetric feature mismatch".into());
            }
            for u in [2, 3] {
                let (ss, qq) = scaled(s, q, u);
                let (_, _, se2, se3) = observation(ss, qq)?;
                if (se2, se3) != (e2, e3) {
                    return Err("verifier scaled feature mismatch".into());
                }
            }
            let label = *label_map.get(id.as_str()).ok_or("verifier missing label")?;
            if label[1] != s.id || parse_u64(&label[2])? != k % 3 {
                return Err("verifier label mismatch".into());
            }
            let cost = *cost_map.get(id.as_str()).ok_or("verifier missing cost")?;
            if parse_u64(&cost[7])? != s.r - 1 || parse_u64(&cost[8])? != 3 * (s.r - 2) {
                return Err("verifier semantic cost mismatch".into());
            }
            for value in &cost[1..7] {
                if parse_u64(value)? == 0 {
                    return Err("verifier zero charged phase counter".into());
                }
            }
            checked += 1;
        }
    }
    if expected_ids.len() != features.len() {
        return Err("verifier unexpected target set".into());
    }
    println!(
        "h124 verifier: pass curves={} targets={checked}",
        SPECS.len()
    );
    Ok(())
}

fn selftest() -> Result<(), String> {
    for s in SPECS {
        if !lies(s.g, s) || all_affine(s).len() as u64 + 1 != s.r {
            return Err("verifier fixture failed".into());
        }
    }
    let (covers, traces, e2, e3) = observation(SPECS[0], SPECS[0].g)?;
    if covers != [119, 95, 95] || traces != [-16, 8, 8] || (e2, e3) != (0, 2) {
        return Err("verifier observation fixture failed".into());
    }
    println!("h124 verifier selftest: pass");
    Ok(())
}

fn run() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    match args.as_slice() {
        [_, flag] if flag == "--selftest" => selftest(),
        [_, flag, features, labels, costs] if flag == "--verify" => verify(features, labels, costs),
        _ => Err(
            "usage: h124-verifier --selftest | --verify FEATURES.tsv LABELS.tsv COSTS.tsv".into(),
        ),
    }
}

fn main() {
    if let Err(error) = run() {
        eprintln!("{error}");
        std::process::exit(1);
    }
}

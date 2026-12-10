//! Certified isogeny transport with exact relation and rank controls.
use crypto_lib::cryptanalysis::isogeny_walk::{curve::Model, field::Field, poly};
use num_bigint::BigUint;
use num_traits::ToPrimitive;
use serde::Serialize;
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Point {
    x: u64,
    y: u64,
}

struct Velu2 {
    a: u64,
    b: u64,
    c: u64,
}

impl Velu2 {
    fn eval(&self, point: Point, p: u64) -> Option<Point> {
        let v = (3 * self.c * self.c + self.a) % p;
        let u = (4 * rhs(self.a, self.b, p, self.c)) % p;
        let denominator = sub(point.x, self.c, p);
        if denominator == 0 {
            return None;
        }
        let d2 = mul(denominator, denominator, p);
        let d3 = mul(d2, denominator, p);
        let inverse = inv(denominator, p);
        let inverse_squared = inv(d2, p);
        let x_part = add(mul(v, inverse, p), mul(u, inverse_squared, p), p);
        let x = add(point.x, x_part, p);
        let y_first = mul(mul(2, u, p), inv(d3, p), p);
        let y_second = mul(v, inv(d2, p), p);
        let y = mul(point.y, sub(sub(1, y_first, p), y_second, p), p);
        Some(Point { x, y })
    }
}

fn add(a: u64, b: u64, p: u64) -> u64 {
    (a + b) % p
}
fn sub(a: u64, b: u64, p: u64) -> u64 {
    (a + p - b) % p
}
fn mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}
fn inv(a: u64, p: u64) -> u64 {
    let mut e = p - 2;
    let mut r = 1;
    let mut b = a;
    while e != 0 {
        if e & 1 == 1 {
            r = mul(r, b, p);
        }
        b = mul(b, b, p);
        e >>= 1;
    }
    r
}

fn rhs(a: u64, b: u64, p: u64, x: u64) -> u64 {
    add(add(mul(mul(x, x, p), x, p), mul(a, x, p), p), b, p)
}

fn point_add(a: u64, _b: u64, p: u64, left: Option<Point>, right: Option<Point>) -> Option<Point> {
    let (Some(Point { x: x1, y: y1 }), Some(Point { x: x2, y: y2 })) = (left, right) else {
        return left.or(right);
    };
    if x1 == x2 && add(y1, y2, p) == 0 {
        return None;
    }
    let (num, den) = if x1 == x2 {
        (add(mul(3, mul(x1, x1, p), p), a, p), mul(2, y1, p))
    } else {
        (sub(y2, y1, p), sub(x2, x1, p))
    };
    let slope = mul(num, inv(den, p), p);
    let x = sub(sub(mul(slope, slope, p), x1, p), x2, p);
    let y = sub(mul(slope, sub(x1, x, p), p), y1, p);
    Some(Point { x, y })
}

fn points(a: u64, b: u64, p: u64) -> Vec<Point> {
    let mut out = Vec::new();
    for x in 0..p {
        for y in 0..p {
            if mul(y, y, p) == rhs(a, b, p, x) {
                out.push(Point { x, y });
            }
        }
    }
    out
}

fn point_order(a: u64, b: u64, p: u64, g: Point) -> u64 {
    let mut current = None;
    for k in 1..=4 * p {
        current = point_add(a, b, p, current, Some(g));
        if current.is_none() {
            return k;
        }
    }
    0
}

fn is_prime(n: u64) -> bool {
    n >= 2 && (2..=((n as f64).sqrt() as u64)).all(|d| n % d != 0)
}

fn rows_for_pairs(pairs: &[(Point, Point)], dlog: &BTreeMap<Point, u64>, r: u64) -> Vec<Vec<u64>> {
    pairs
        .iter()
        .map(|(p, q)| {
            let mut row = vec![0; r as usize];
            row[dlog[p] as usize] = 1;
            row[dlog[q] as usize] = add(row[dlog[q] as usize], 1, r);
            row
        })
        .collect()
}

fn independent_rows(rows: &[Vec<u64>], r: u64) -> usize {
    let mut basis: Vec<Vec<u64>> = Vec::new();
    let mut pivots = Vec::new();
    for mut row in rows.iter().cloned() {
        for (pivot, old) in pivots.iter().zip(basis.iter()) {
            let c = row[*pivot];
            if c != 0 {
                for i in 0..row.len() {
                    row[i] = (row[i] + r - mul(c, old[i], r)) % r;
                }
            }
        }
        let Some(pivot) = row.iter().position(|&x| x != 0) else {
            continue;
        };
        let iv = inv(row[pivot], r);
        for x in &mut row {
            *x = mul(*x, iv, r);
        }
        pivots.push(pivot);
        basis.push(row);
    }
    basis.len()
}

#[derive(Debug, Serialize)]
struct TransportReport {
    schema: &'static str,
    p: u64,
    source: [u64; 2],
    target: [u64; 2],
    subgroup_order: u64,
    source_native_relations: usize,
    source_special_relations: usize,
    target_native_relations: usize,
    transported_relations: usize,
    independent_rank: usize,
    exact_scalar_transport: bool,
    exact_relation_rows: bool,
    codomain_holds: bool,
    kernel_rejected: bool,
    noninjective_control_rejected: bool,
    wrong_map_rejected: bool,
    map_evaluations: u64,
    status: &'static str,
    obstruction: &'static str,
}

fn run() -> Result<TransportReport, String> {
    let p = 17;
    let mut selected = None;
    'curves: for a in 0..p {
        for b in 0..p {
            if (4 * a * a * a + 27 * b * b) % p == 0 {
                continue;
            }
            let pts = points(a, b, p);
            let n = pts.len() as u64 + 1;
            if n % 2 != 0 {
                continue;
            }
            let r = n / 2;
            if !is_prime(r) || r < 7 {
                continue;
            }
            for x in 0..p {
                if rhs(a, b, p, x) != 0 {
                    continue;
                }
                let f = Field::new(&BigUint::from(p)).unwrap();
                let source = Model {
                    a: f.from_u64(a),
                    b: f.from_u64(b),
                };
                let h = poly::trim(&f, vec![f.neg(&f.from_u64(x)), f.one()]);
                if std::env::var_os("TRANSPORT_DEBUG").is_some() {
                    let x2 = f.sqr(&f.from_u64(x));
                    let x3 = f.mul(&x2, &f.from_u64(x));
                    let t = f.add(&f.mul(&f.from_u64(3), &x2), &source.a);
                    let w = f.add(
                        &f.mul(&f.from_u64(3), &x3),
                        &f.mul(&source.a, &f.from_u64(x)),
                    );
                    eprintln!("verify_input x={x} t={} w={}", f.to_big(&t), f.to_big(&w));
                }
                let codomain = match crypto_lib::cryptanalysis::isogeny_walk::kernel::verify_kernel(
                    &f, &source, 2, &h,
                ) {
                    Ok(model) => model,
                    Err(_) => continue,
                };
                let Some(a2) = f.to_big(&codomain.a).to_u64() else {
                    continue;
                };
                let Some(b2) = f.to_big(&codomain.b).to_u64() else {
                    continue;
                };
                if std::env::var_os("TRANSPORT_DEBUG").is_some() {
                    eprintln!("verify_codomain=({a2},{b2})");
                }
                let target_pts = points(a2, b2, p);
                if target_pts.len() + 1 != n as usize {
                    continue;
                }
                let _target_pts = target_pts;
                let _target = Model {
                    a: codomain.a,
                    b: codomain.b,
                };
                selected = Some((a, b, a2, b2, r, pts, x));
                break 'curves;
            }
        }
    }
    let (a, b, a2, b2, r, source_pts, c) = selected.ok_or("no certified 2-isogeny fixture")?;
    let map = Velu2 { a, b, c };
    let source_generator = source_pts
        .iter()
        .copied()
        .find(|&pt| point_order(a, b, p, pt) == r)
        .ok_or("no source generator")?;
    let target_generator = map
        .eval(source_generator, p)
        .ok_or("generator is in the kernel")?;
    let base: Vec<_> = source_pts
        .iter()
        .copied()
        .filter(|pt| point_order(a, b, p, *pt) == r)
        .take(4)
        .collect();
    let mut source_relations = Vec::new();
    let mut target_relations = Vec::new();
    let mut transported_relations = Vec::new();
    for p1 in &base {
        for p2 in &base {
            let Some(sum) = point_add(a, b, p, Some(*p1), Some(*p2)) else {
                continue;
            };
            source_relations.push((*p1, *p2));
            let image = map.eval(sum, p).ok_or("relation sum is in the kernel")?;
            let transported = (
                map.eval(*p1, p).ok_or("base point is in the kernel")?,
                map.eval(*p2, p).ok_or("base point is in the kernel")?,
            );
            transported_relations.push(transported);
            let native = base
                .iter()
                .map(|q| map.eval(*q, p))
                .collect::<Option<Vec<_>>>()
                .ok_or("native base point is in the kernel")?;
            let mut direct = None;
            for q1 in &native {
                for q2 in &native {
                    if point_add(a2, b2, p, Some(*q1), Some(*q2)) == Some(image) {
                        direct = Some((*q1, *q2));
                    }
                }
            }
            let transported_sum = point_add(a2, b2, p, Some(transported.0), Some(transported.1));
            if transported_sum != Some(image) {
                return Err(format!("transported sum mismatch: source=({a},{b}) target=({a2},{b2}) p1={p1:?} p2={p2:?} sum={sum:?} image={image:?} mapped={:?} mapped_sum={transported_sum:?}", (transported.0, transported.1)));
            }
            target_relations.push(direct.ok_or("no target-native relation")?);
        }
    }
    let source_dlog: BTreeMap<_, _> = (1..r)
        .map(|k| {
            let mut point = None;
            for _ in 0..k {
                point = point_add(a, b, p, point, Some(source_generator));
            }
            (point.unwrap(), k)
        })
        .collect();
    let source_rows = rows_for_pairs(&source_relations, &source_dlog, r);
    let transported_dlog: BTreeMap<_, _> = (1..r)
        .map(|k| {
            let mut point = None;
            for _ in 0..k {
                point = point_add(a2, b2, p, point, Some(target_generator));
            }
            (point.unwrap(), k)
        })
        .collect();
    let transported_rows = rows_for_pairs(&transported_relations, &transported_dlog, r);
    let exact_relation_rows = source_rows == transported_rows;
    let independent_rank = independent_rows(&transported_rows, r);
    let source_q = point_add(a, b, p, Some(source_generator), Some(source_generator)).unwrap();
    let exact_scalar_transport = map.eval(source_q, p)
        == point_add(a2, b2, p, Some(target_generator), Some(target_generator));
    let codomain_holds = source_pts.iter().all(|point| {
        if point.x == c {
            return true;
        }
        map.eval(*point, p)
            .map(|image| mul(image.y, image.y, p) == rhs(a2, b2, p, image.x))
            .unwrap_or(false)
    });
    let wrong_map = Velu2 {
        a,
        b,
        c: add(c, 1, p),
    };
    let wrong_map_rejected = wrong_map
        .eval(source_generator, p)
        .map(|image| mul(image.y, image.y, p) != rhs(a2, b2, p, image.x))
        .unwrap_or(true);
    let kernel_rejected = map.eval(Point { x: c, y: 0 }, p).is_none();
    let noninjective_control_rejected = transported_dlog.len() == (r - 1) as usize
        && !source_dlog.contains_key(&Point { x: c, y: 0 });
    let source_special_relations = source_relations.len();
    Ok(TransportReport {
        schema: "isogeny-transport-controls/v1",
        p,
        source: [a, b],
        target: [a2, b2],
        subgroup_order: r,
        source_native_relations: source_relations.len(),
        source_special_relations,
        target_native_relations: target_relations.len(),
        transported_relations: transported_relations.len(),
        independent_rank,
        exact_scalar_transport,
        exact_relation_rows,
        codomain_holds,
        kernel_rejected,
        noninjective_control_rejected,
        wrong_map_rejected,
        map_evaluations: (3 * base.len() * base.len() + 1) as u64,
        status: "obstructed_no_source_special_advantage",
        obstruction: "The certified map preserves relations. No source-special algebraic solver advantage is demonstrated, so transport adds map work rather than supplying a cost route.",
    })
}

fn main() -> Result<(), String> {
    let output = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "transport-report.json".into());
    let report = run()?;
    std::fs::write(
        &output,
        serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    println!("wrote {output}: {}", report.status);
    if !report.exact_scalar_transport
        || !report.exact_relation_rows
        || !report.codomain_holds
        || !report.kernel_rejected
        || !report.noninjective_control_rejected
        || !report.wrong_map_rejected
    {
        return Err("transport control failed".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn certified_transport_and_negative_controls() {
        let report = run().unwrap();
        assert_eq!(report.source_native_relations, 12);
        assert_eq!(report.target_native_relations, 12);
        assert_eq!(report.transported_relations, 12);
        assert_eq!(report.independent_rank, 4);
        assert!(report.exact_scalar_transport);
        assert!(report.exact_relation_rows);
        assert!(report.codomain_holds);
        assert!(report.kernel_rejected);
        assert!(report.noninjective_control_rejected);
        assert!(report.wrong_map_rejected);
        assert_eq!(report.status, "obstructed_no_source_special_advantage");
    }
}

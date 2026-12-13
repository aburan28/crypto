use serde::Serialize;
use std::collections::BTreeSet;

#[derive(Debug, Clone, Default, Serialize, PartialEq, Eq)]
pub struct Cost {
    pub fp_add: u64,
    pub fp_mul: u64,
    pub fp_inv: u64,
    pub group_add: u64,
    pub polynomial_mul: u64,
    pub polynomial_eval: u64,
    pub original_equation_checks: u64,
    pub group_replays: u64,
    pub roots_found: u64,
}

impl Cost {
    pub fn add_assign(&mut self, other: &Self) {
        self.fp_add += other.fp_add;
        self.fp_mul += other.fp_mul;
        self.fp_inv += other.fp_inv;
        self.group_add += other.group_add;
        self.polynomial_mul += other.polynomial_mul;
        self.polynomial_eval += other.polynomial_eval;
        self.original_equation_checks += other.original_equation_checks;
        self.group_replays += other.group_replays;
        self.roots_found += other.roots_found;
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Field {
    pub p: u64,
}

impl Field {
    pub fn new(p: u64) -> Self {
        assert!(p > 3);
        Self { p }
    }

    pub fn norm(&self, x: i128) -> u64 {
        x.rem_euclid(i128::from(self.p)) as u64
    }

    pub fn add_pure(&self, a: u64, b: u64) -> u64 {
        (u128::from(a) + u128::from(b)).rem_euclid(u128::from(self.p)) as u64
    }

    pub fn sub_pure(&self, a: u64, b: u64) -> u64 {
        self.add_pure(a, self.p - b)
    }

    pub fn mul_pure(&self, a: u64, b: u64) -> u64 {
        (u128::from(a) * u128::from(b)).rem_euclid(u128::from(self.p)) as u64
    }

    pub fn square_pure(&self, a: u64) -> u64 {
        self.mul_pure(a, a)
    }

    pub fn inv_pure(&self, a: u64) -> Option<u64> {
        if a == 0 {
            return None;
        }
        let mut result = 1;
        let mut base = a;
        let mut exponent = self.p - 2;
        while exponent != 0 {
            if exponent & 1 == 1 {
                result = self.mul_pure(result, base);
            }
            base = self.square_pure(base);
            exponent >>= 1;
        }
        Some(result)
    }

    fn add(&self, a: u64, b: u64, cost: &mut Cost) -> u64 {
        cost.fp_add += 1;
        self.add_pure(a, b)
    }

    fn sub(&self, a: u64, b: u64, cost: &mut Cost) -> u64 {
        cost.fp_add += 1;
        self.sub_pure(a, b)
    }

    fn mul(&self, a: u64, b: u64, cost: &mut Cost) -> u64 {
        cost.fp_mul += 1;
        self.mul_pure(a, b)
    }

    fn inv(&self, a: u64, cost: &mut Cost) -> Option<u64> {
        cost.fp_inv += 1;
        let mut result = 1;
        let mut base = a;
        let mut exponent = self.p.checked_sub(2)?;
        if a == 0 {
            return None;
        }
        while exponent != 0 {
            if exponent & 1 == 1 {
                result = self.mul(result, base, cost);
            }
            base = self.mul(base, base, cost);
            exponent >>= 1;
        }
        Some(result)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Debug, Clone)]
pub struct Curve {
    pub field: Field,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn contains_pure(&self, point: Point) -> bool {
        match point {
            Point::Infinity => true,
            Point::Affine { x, y } => {
                let rhs = self.field.add_pure(
                    self.field.add_pure(
                        self.field.mul_pure(self.field.square_pure(x), x),
                        self.field.mul_pure(self.a, x),
                    ),
                    self.b,
                );
                self.field.square_pure(y) == rhs
            }
        }
    }
}

fn counted_point_add(curve: &Curve, left: Point, right: Point, cost: &mut Cost) -> Point {
    cost.group_add += 1;
    let f = curve.field;
    match (left, right) {
        (Point::Infinity, p) | (p, Point::Infinity) => p,
        (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
            if x1 == x2 && f.add_pure(y1, y2) == 0 {
                return Point::Infinity;
            }
            let (numerator, denominator) = if x1 == x2 && y1 == y2 {
                let numerator = f.add(f.mul(3, f.mul(x1, x1, cost), cost), curve.a, cost);
                (numerator, f.mul(2, y1, cost))
            } else {
                (f.sub(y2, y1, cost), f.sub(x2, x1, cost))
            };
            let Some(inverse) = f.inv(denominator, cost) else {
                return Point::Infinity;
            };
            let slope = f.mul(numerator, inverse, cost);
            let x3 = f.sub(f.sub(f.mul(slope, slope, cost), x1, cost), x2, cost);
            let y3 = f.sub(f.mul(slope, f.sub(x1, x3, cost), cost), y1, cost);
            Point::Affine { x: x3, y: y3 }
        }
    }
}

fn independent_point_add(curve: &Curve, left: Point, right: Point) -> Point {
    let f = curve.field;
    match (left, right) {
        (Point::Infinity, p) | (p, Point::Infinity) => p,
        (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
            if x1 == x2 && f.add_pure(y1, y2) == 0 {
                return Point::Infinity;
            }
            let (num, den) = if x1 == x2 && y1 == y2 {
                (
                    f.add_pure(f.mul_pure(3, f.square_pure(x1)), curve.a),
                    f.mul_pure(2, y1),
                )
            } else {
                (f.sub_pure(y2, y1), f.sub_pure(x2, x1))
            };
            let Some(inv) = f.inv_pure(den) else {
                return Point::Infinity;
            };
            let lambda = f.mul_pure(num, inv);
            let x = f.sub_pure(f.sub_pure(f.square_pure(lambda), x1), x2);
            let y = f.sub_pure(f.mul_pure(lambda, f.sub_pure(x1, x)), y1);
            Point::Affine { x, y }
        }
    }
}

#[derive(Debug, Clone)]
pub struct SplitGraphFixture {
    pub curve: Curve,
    pub h: Vec<u64>,
    pub vertices: Vec<u64>,
    pub generator: Point,
    pub group_order: u64,
}

#[derive(Debug, Clone, Serialize, PartialEq, Eq, PartialOrd, Ord)]
pub struct Witness {
    pub x: u64,
    pub z: u64,
    pub epsilon: i8,
    pub eta: i8,
}

#[derive(Debug, Clone, Serialize)]
pub struct TargetRow {
    pub target_ordinal: u64,
    pub target: [u64; 2],
    pub candidate_cost: Cost,
    pub dense_cost: Cost,
    pub candidate_witnesses: Vec<Witness>,
    pub dense_witnesses: Vec<Witness>,
    pub exact_match: bool,
}

#[derive(Debug, Clone, Serialize)]
pub struct SplitGraphReport {
    pub schema: &'static str,
    pub fixture: &'static str,
    pub targets: usize,
    pub candidate_relations: usize,
    pub dense_relations: usize,
    pub all_exact: bool,
    pub candidate_total: Cost,
    pub dense_total: Cost,
    pub graph_construction_cost: Option<Cost>,
    pub rows: Vec<TargetRow>,
}

pub fn f17_fixture() -> SplitGraphFixture {
    let field = Field::new(17);
    SplitGraphFixture {
        curve: Curve { field, a: 2, b: 2 },
        h: vec![9, 9, 4],
        vertices: vec![5, 6, 10, 16],
        generator: Point::Affine { x: 5, y: 1 },
        group_order: 19,
    }
}

fn trim(poly: &mut Vec<u64>) {
    while poly.last() == Some(&0) {
        poly.pop();
    }
}

fn eval_poly(field: Field, poly: &[u64], x: u64, cost: &mut Cost) -> u64 {
    cost.polynomial_eval += 1;
    let mut result = 0;
    for &coefficient in poly.iter().rev() {
        result = field.add(field.mul(result, x, cost), coefficient, cost);
    }
    result
}

fn eval_poly_pure(field: Field, poly: &[u64], x: u64) -> u64 {
    let mut result = 0;
    for &coefficient in poly.iter().rev() {
        result = field.add_pure(field.mul_pure(result, x), coefficient);
    }
    result
}

fn mul_poly(field: Field, left: &[u64], right: &[u64], cost: &mut Cost) -> Vec<u64> {
    cost.polynomial_mul += 1;
    if left.is_empty() || right.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0; left.len() + right.len() - 1];
    for (i, &a) in left.iter().enumerate() {
        for (j, &b) in right.iter().enumerate() {
            let product = field.mul(a, b, cost);
            out[i + j] = field.add(out[i + j], product, cost);
        }
    }
    trim(&mut out);
    out
}

fn sub_poly(field: Field, left: &[u64], right: &[u64], cost: &mut Cost) -> Vec<u64> {
    let n = left.len().max(right.len());
    let mut out = vec![0; n];
    for (i, coefficient) in out.iter_mut().enumerate() {
        let a = left.get(i).copied().unwrap_or(0);
        let b = right.get(i).copied().unwrap_or(0);
        *coefficient = field.sub(a, b, cost);
    }
    trim(&mut out);
    out
}

pub fn shared_eliminant(fixture: &SplitGraphFixture, target: Point, cost: &mut Cost) -> Vec<u64> {
    let Point::Affine { x: r, y: s } = target else {
        return Vec::new();
    };
    let f = fixture.curve.field;
    let r2 = f.mul(r, r, cost);
    let d_constant = f.add(r2, fixture.curve.a, cost);
    let d = vec![d_constant, r, 1];
    let u = vec![f.sub(0, r, cost), 1];
    let s2 = f.mul(s, s, cost);
    let h2 = mul_poly(f, &fixture.h, &fixture.h, cost);
    let mut h2_minus_s2 = h2;
    if h2_minus_s2.is_empty() {
        h2_minus_s2.push(f.sub(0, s2, cost));
    } else {
        h2_minus_s2[0] = f.sub(h2_minus_s2[0], s2, cost);
    }
    let u2 = mul_poly(f, &u, &u, cost);
    let d2 = mul_poly(f, &d, &d, cost);
    let left = mul_poly(f, &u2, &d2, cost);
    let right = mul_poly(f, &h2_minus_s2, &h2_minus_s2, cost);
    sub_poly(f, &left, &right, cost)
}

fn graph_point(fixture: &SplitGraphFixture, x: u64, sign: i8) -> Option<Point> {
    if !fixture.vertices.contains(&x) {
        return None;
    }
    let y0 = eval_poly_pure(fixture.curve.field, &fixture.h, x);
    let y = if sign == 1 {
        y0
    } else {
        fixture.curve.field.sub_pure(0, y0)
    };
    let point = Point::Affine { x, y };
    fixture.curve.contains_pure(point).then_some(point)
}

fn original_system_holds(
    fixture: &SplitGraphFixture,
    target: Point,
    x: u64,
    z: u64,
    m: u64,
    epsilon: i8,
    eta: i8,
) -> bool {
    let Point::Affine { x: r, y: s } = target else {
        return false;
    };
    let f = fixture.curve.field;
    let g1 = f.sub_pure(f.sub_pure(f.sub_pure(f.square_pure(m), x), z), r);
    let g2 = f.sub_pure(
        f.sub_pure(
            f.sub_pure(
                f.sub_pure(f.mul_pure(x, z), f.square_pure(r)),
                f.mul_pure(r, f.square_pure(m)),
            ),
            fixture.curve.a,
        ),
        f.mul_pure(f.mul_pure(2, m), s),
    );
    let hx = eval_poly_pure(f, &fixture.h, x);
    let hz = eval_poly_pure(f, &fixture.h, z);
    let ex = if epsilon == 1 { hx } else { f.sub_pure(0, hx) };
    let ez = if eta == 1 { hz } else { f.sub_pure(0, hz) };
    let qx = f.add_pure(f.sub_pure(ex, f.mul_pure(m, f.sub_pure(x, r))), s);
    let qz = f.add_pure(f.sub_pure(ez, f.mul_pure(m, f.sub_pure(z, r))), s);
    g1 == 0 && g2 == 0 && qx == 0 && qz == 0
}

pub fn triangular_relations(fixture: &SplitGraphFixture, target: Point) -> (Vec<Witness>, Cost) {
    let mut cost = Cost::default();
    let f = fixture.curve.field;
    let Point::Affine { x: r, y: s } = target else {
        return (Vec::new(), cost);
    };
    let eliminant = shared_eliminant(fixture, target, &mut cost);
    let mut witnesses = BTreeSet::new();
    for x in 0..f.p {
        if eval_poly(f, &eliminant, x, &mut cost) != 0 {
            continue;
        }
        cost.roots_found += 1;
        let hx = eval_poly(f, &fixture.h, x, &mut cost);
        for epsilon in [-1i8, 1] {
            let signed_h = if epsilon == 1 {
                hx
            } else {
                f.sub(0, hx, &mut cost)
            };
            let numerator = f.add(signed_h, s, &mut cost);
            let u = f.sub(x, r, &mut cost);
            let m = if u != 0 {
                let Some(inverse) = f.inv(u, &mut cost) else {
                    unreachable!()
                };
                f.mul(numerator, inverse, &mut cost)
            } else {
                if numerator != 0 {
                    continue;
                }
                if s != 0 {
                    let d_at_r = f.add(
                        f.add(
                            f.mul(3, f.mul(r, r, &mut cost), &mut cost),
                            fixture.curve.a,
                            &mut cost,
                        ),
                        0,
                        &mut cost,
                    );
                    let denominator = f.mul(2, s, &mut cost);
                    let Some(inverse) = f.inv(denominator, &mut cost) else {
                        continue;
                    };
                    f.sub(0, f.mul(d_at_r, inverse, &mut cost), &mut cost)
                } else {
                    // The zero-ordinate chart is handled by the bounded exceptional scan below.
                    continue;
                }
            };
            let m2 = f.mul(m, m, &mut cost);
            let z = f.sub(f.sub(m2, x, &mut cost), r, &mut cost);
            let hz = eval_poly(f, &fixture.h, z, &mut cost);
            for eta in [-1i8, 1] {
                cost.original_equation_checks += 1;
                let signed_hz = if eta == 1 {
                    hz
                } else {
                    f.sub(0, hz, &mut cost)
                };
                let qz = f.add(
                    f.sub(
                        signed_hz,
                        f.mul(m, f.sub(z, r, &mut cost), &mut cost),
                        &mut cost,
                    ),
                    s,
                    &mut cost,
                );
                if qz != 0 || !original_system_holds(fixture, target, x, z, m, epsilon, eta) {
                    continue;
                }
                let (Some(p), Some(q)) = (
                    graph_point(fixture, x, epsilon),
                    graph_point(fixture, z, eta),
                ) else {
                    continue;
                };
                cost.group_replays += 1;
                let mut replay_cost = Cost::default();
                let replay = counted_point_add(&fixture.curve, p, q, &mut replay_cost);
                cost.add_assign(&replay_cost);
                if replay == target && independent_point_add(&fixture.curve, p, q) == target {
                    witnesses.insert(Witness { x, z, epsilon, eta });
                }
            }
        }
    }
    if s == 0 {
        // Complete the x=r, y=0 chart without searching coordinate pairs.
        for epsilon in [-1i8, 1] {
            let hx = eval_poly(f, &fixture.h, r, &mut cost);
            let signed_h = if epsilon == 1 {
                hx
            } else {
                f.sub(0, hx, &mut cost)
            };
            if signed_h != 0 {
                continue;
            }
            let d_at_r = f.add(
                f.mul(3, f.mul(r, r, &mut cost), &mut cost),
                fixture.curve.a,
                &mut cost,
            );
            if d_at_r != 0 {
                continue;
            }
            for m in 0..f.p {
                let z = f.sub(f.sub(f.mul(m, m, &mut cost), r, &mut cost), r, &mut cost);
                for eta in [-1i8, 1] {
                    cost.original_equation_checks += 1;
                    if !original_system_holds(fixture, target, r, z, m, epsilon, eta) {
                        continue;
                    }
                    let (Some(p), Some(q)) = (
                        graph_point(fixture, r, epsilon),
                        graph_point(fixture, z, eta),
                    ) else {
                        continue;
                    };
                    let mut replay_cost = Cost::default();
                    let replay = counted_point_add(&fixture.curve, p, q, &mut replay_cost);
                    cost.group_replays += 1;
                    cost.add_assign(&replay_cost);
                    if replay == target && independent_point_add(&fixture.curve, p, q) == target {
                        witnesses.insert(Witness {
                            x: r,
                            z,
                            epsilon,
                            eta,
                        });
                    }
                }
            }
        }
    }
    (witnesses.into_iter().collect(), cost)
}

pub fn dense_relations(fixture: &SplitGraphFixture, target: Point) -> (Vec<Witness>, Cost) {
    let mut cost = Cost::default();
    let mut witnesses = BTreeSet::new();
    for &x in &fixture.vertices {
        for epsilon in [-1i8, 1] {
            let p = graph_point(fixture, x, epsilon).expect("fixture graph point");
            for &z in &fixture.vertices {
                for eta in [-1i8, 1] {
                    let q = graph_point(fixture, z, eta).expect("fixture graph point");
                    if counted_point_add(&fixture.curve, p, q, &mut cost) == target {
                        witnesses.insert(Witness { x, z, epsilon, eta });
                    }
                }
            }
        }
    }
    (witnesses.into_iter().collect(), cost)
}

pub fn run_f17() -> SplitGraphReport {
    let fixture = f17_fixture();
    let mut target = Point::Infinity;
    let mut rows = Vec::new();
    let mut candidate_total = Cost::default();
    let mut dense_total = Cost::default();
    for ordinal in 1..fixture.group_order {
        target = independent_point_add(&fixture.curve, target, fixture.generator);
        let (candidate_witnesses, candidate_cost) = triangular_relations(&fixture, target);
        let (dense_witnesses, dense_cost) = dense_relations(&fixture, target);
        candidate_total.add_assign(&candidate_cost);
        dense_total.add_assign(&dense_cost);
        let Point::Affine { x, y } = target else {
            unreachable!()
        };
        let exact_match = candidate_witnesses == dense_witnesses;
        rows.push(TargetRow {
            target_ordinal: ordinal,
            target: [x, y],
            candidate_cost,
            dense_cost,
            candidate_witnesses,
            dense_witnesses,
            exact_match,
        });
    }
    let candidate_relations = rows.iter().map(|row| row.candidate_witnesses.len()).sum();
    let dense_relations = rows.iter().map(|row| row.dense_witnesses.len()).sum();
    let all_exact = rows.iter().all(|row| row.exact_match);
    SplitGraphReport {
        schema: "split-graph-extraction/v1",
        fixture: "F17-quadratic",
        targets: rows.len(),
        candidate_relations,
        dense_relations,
        all_exact,
        candidate_total,
        dense_total,
        graph_construction_cost: None,
        rows,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixture_has_expected_graph_and_group() {
        let fixture = f17_fixture();
        let mut order = Point::Infinity;
        for _ in 0..fixture.group_order {
            order = independent_point_add(&fixture.curve, order, fixture.generator);
        }
        assert_eq!(order, Point::Infinity);
        for &x in &fixture.vertices {
            for sign in [-1, 1] {
                assert!(fixture
                    .curve
                    .contains_pure(graph_point(&fixture, x, sign).unwrap()));
            }
        }
    }

    #[test]
    fn shared_extractor_matches_dense_on_every_finite_target() {
        let report = run_f17();
        assert!(report.all_exact);
        assert_eq!(report.targets, 18);
        assert_eq!(report.candidate_relations, 56);
        assert_eq!(report.dense_relations, 56);
        assert!(report.graph_construction_cost.is_none());
    }

    #[test]
    fn eliminant_has_no_hidden_pair_search_and_recovers_doubles() {
        let report = run_f17();
        assert!(report
            .rows
            .iter()
            .flat_map(|r| &r.candidate_witnesses)
            .any(|w| w.x == w.z));
        assert_eq!(report.candidate_total.group_add, 56);
        assert_eq!(report.dense_total.group_add, 18 * 64);
    }
}

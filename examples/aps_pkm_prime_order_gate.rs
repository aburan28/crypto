//! Reproducible prime-order gate for labeled coordinate-tower factor bases.
//! The control scalar is used only in `main` and tests to make public Q points.
//! Add a new `Recipe` implementation to test a proposed construction.

use std::collections::{HashMap, HashSet};

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
struct Point {
    x: i64,
    y: i64,
    infinity: bool,
}

const O: Point = Point {
    x: 0,
    y: 0,
    infinity: true,
};

#[derive(Clone, Copy)]
struct Curve {
    p: i64,
    a: i64,
    b: i64,
    n: i64,
    g: Point,
}

const TOY: Curve = Curve {
    p: 101,
    a: 1,
    b: 32,
    n: 101,
    g: Point {
        x: 4,
        y: 10,
        infinity: false,
    },
};

const MAX_STAGE_DEGREE: usize = 4;
const MAX_TERMINAL_DEGREE: usize = 3;
const MAX_DEPTH: usize = 3;

#[derive(Clone, Copy, Default)]
struct Cost {
    group_adds: u64,
    field_muls: u64,
    field_invs: u64,
    scalar_mods: u64,
    hash_calls: u64,
    tower_evals: u64,
    pair_candidates: u64,
}

impl Curve {
    fn fp(self, x: i64) -> i64 {
        x.rem_euclid(self.p)
    }

    fn mul_fp(self, a: i64, b: i64, cost: &mut Cost) -> i64 {
        cost.field_muls += 1;
        self.fp(a * b)
    }

    fn inv_fp(self, a: i64, cost: &mut Cost) -> i64 {
        let a = self.fp(a);
        assert_ne!(a, 0);
        cost.field_invs += 1;
        // The cost vector treats inversion as a separate field primitive.
        let mut answer = 1;
        for _ in 0..self.p - 2 {
            answer = self.fp(answer * a);
        }
        answer
    }

    fn neg(self, point: Point) -> Point {
        if point.infinity {
            point
        } else {
            Point {
                y: self.fp(-point.y),
                ..point
            }
        }
    }

    fn add(self, left: Point, right: Point, cost: &mut Cost) -> Point {
        if left.infinity {
            return right;
        }
        if right.infinity {
            return left;
        }
        cost.group_adds += 1;
        if left.x == right.x && self.fp(left.y + right.y) == 0 {
            return O;
        }
        let slope = if left == right {
            let x2 = self.mul_fp(left.x, left.x, cost);
            let inverse = self.inv_fp(2 * left.y, cost);
            self.mul_fp(3 * x2 + self.a, inverse, cost)
        } else {
            let inverse = self.inv_fp(right.x - left.x, cost);
            self.mul_fp(right.y - left.y, inverse, cost)
        };
        let x = self.fp(self.mul_fp(slope, slope, cost) - left.x - right.x);
        let y = self.fp(self.mul_fp(slope, left.x - x, cost) - left.y);
        Point {
            x,
            y,
            infinity: false,
        }
    }

    fn scale(self, mut scalar: i64, mut point: Point, cost: &mut Cost) -> Point {
        if scalar < 0 {
            scalar = -scalar;
            point = self.neg(point);
        }
        let mut result = O;
        while scalar > 0 {
            if scalar & 1 == 1 {
                result = self.add(result, point, cost);
            }
            scalar >>= 1;
            if scalar > 0 {
                point = self.add(point, point, cost);
            }
        }
        result
    }

    fn inv_scalar(self, value: i64, cost: &mut Cost) -> Option<i64> {
        for z in 1..self.n {
            cost.scalar_mods += 1;
            if (value * z).rem_euclid(self.n) == 1 {
                return Some(z);
            }
        }
        None
    }
}

#[derive(Clone)]
struct RationalMap {
    numerator: Vec<i64>,
    denominator: Vec<i64>,
}

impl RationalMap {
    fn identity() -> Self {
        Self {
            numerator: vec![0, 1],
            denominator: vec![1],
        }
    }

    fn doubling(curve: Curve, cost: &mut Cost) -> Self {
        // x([2]R) = (x^4 - 2a*x^2 - 8b*x + a^2)/(4*(x^3+a*x+b)).
        let a2 = curve.mul_fp(curve.a, curve.a, cost);
        Self {
            numerator: vec![a2, -8 * curve.b, -2 * curve.a, 0, 1],
            denominator: vec![4 * curve.b, 4 * curve.a, 0, 4],
        }
    }

    fn degree(&self) -> usize {
        (self.numerator.len() - 1).max(self.denominator.len() - 1)
    }

    fn poly_eval(curve: Curve, coeffs: &[i64], x: i64, cost: &mut Cost) -> i64 {
        let mut result = *coeffs.last().expect("nonempty polynomial");
        for coefficient in coeffs[..coeffs.len() - 1].iter().rev() {
            result = curve.fp(curve.mul_fp(result, x, cost) + coefficient);
        }
        curve.fp(result)
    }

    fn eval(&self, curve: Curve, x: i64, cost: &mut Cost) -> Option<i64> {
        let num = Self::poly_eval(curve, &self.numerator, x, cost);
        let den = Self::poly_eval(curve, &self.denominator, x, cost);
        if den == 0 {
            return None;
        }
        if den == 1 {
            Some(num)
        } else {
            let inverse = curve.inv_fp(den, cost);
            Some(curve.mul_fp(num, inverse, cost))
        }
    }
}

struct Candidate {
    labels: Vec<(i64, i64)>,
    points: Vec<Point>,
    stages: Vec<RationalMap>,
    terminal: Vec<i64>,
    labels_cost: Cost,
    map_cost: Cost,
}

impl Candidate {
    fn tower_value(&self, curve: Curve, mut x: i64, cost: &mut Cost) -> Option<i64> {
        cost.tower_evals += 1;
        for stage in &self.stages {
            x = stage.eval(curve, x, cost)?;
        }
        Some(x)
    }

    fn contains_x(&self, curve: Curve, x: i64, cost: &mut Cost) -> Option<bool> {
        let z = self.tower_value(curve, x, cost)?;
        Some(RationalMap::poly_eval(curve, &self.terminal, z, cost) == 0)
    }

    fn stage_signature(&self) -> String {
        self.stages
            .iter()
            .map(|stage| stage.degree().to_string())
            .collect::<Vec<_>>()
            .join(":")
    }
}

trait Recipe {
    fn name(&self) -> &'static str;
    fn build(&self, curve: Curve, q: Point) -> Candidate;
}

struct DirectTwo;
struct DirectThree;
struct DoublingOrbit;

fn labeled_points(curve: Curve, q: Point, labels: &[(i64, i64)], cost: &mut Cost) -> Vec<Point> {
    labels
        .iter()
        .map(|&(u, v)| {
            let up = curve.scale(u, curve.g, cost);
            let vq = curve.scale(v, q, cost);
            curve.add(up, vq, cost)
        })
        .collect()
}

fn terminal_polynomial(curve: Curve, roots: &[i64], cost: &mut Cost) -> Vec<i64> {
    let mut coefficients = vec![1];
    for &root in roots {
        let mut next = vec![0; coefficients.len() + 1];
        for (i, &coefficient) in coefficients.iter().enumerate() {
            next[i] = curve.fp(next[i] - curve.mul_fp(coefficient, root, cost));
            next[i + 1] = curve.fp(next[i + 1] + coefficient);
        }
        coefficients = next;
    }
    coefficients
}

impl Recipe for DirectTwo {
    fn name(&self) -> &'static str {
        "direct_two"
    }

    fn build(&self, curve: Curve, q: Point) -> Candidate {
        let labels = vec![(1, 0), (0, 1)];
        let mut labels_cost = Cost::default();
        let points = labeled_points(curve, q, &labels, &mut labels_cost);
        let mut map_cost = Cost::default();
        let terminal = terminal_polynomial(
            curve,
            &points.iter().map(|point| point.x).collect::<Vec<_>>(),
            &mut map_cost,
        );
        Candidate {
            terminal,
            points,
            labels,
            stages: vec![RationalMap::identity()],
            labels_cost,
            map_cost,
        }
    }
}

impl Recipe for DirectThree {
    fn name(&self) -> &'static str {
        "direct_three"
    }

    fn build(&self, curve: Curve, q: Point) -> Candidate {
        let labels = vec![(1, 0), (2, 0), (0, 1)];
        let mut labels_cost = Cost::default();
        let points = labeled_points(curve, q, &labels, &mut labels_cost);
        let mut map_cost = Cost::default();
        let terminal = terminal_polynomial(
            curve,
            &points.iter().map(|point| point.x).collect::<Vec<_>>(),
            &mut map_cost,
        );
        Candidate {
            labels,
            points,
            stages: vec![RationalMap::identity()],
            terminal,
            labels_cost,
            map_cost,
        }
    }
}

impl Recipe for DoublingOrbit {
    fn name(&self) -> &'static str {
        "doubling_orbit"
    }

    fn build(&self, curve: Curve, q: Point) -> Candidate {
        let mut labels = Vec::new();
        for j in 0..4 {
            labels.push((1 << j, 0));
        }
        for j in 0..4 {
            labels.push((0, 1 << j));
        }
        let mut labels_cost = Cost::default();
        let points = labeled_points(curve, q, &labels, &mut labels_cost);
        let mut map_cost = Cost::default();
        let doubling = RationalMap::doubling(curve, &mut map_cost);
        let terminal = terminal_polynomial(curve, &[points[3].x, points[7].x], &mut map_cost);
        Candidate {
            terminal,
            points,
            labels,
            stages: vec![doubling; 3],
            labels_cost,
            map_cost,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Status {
    Duplicate,
    BadLabel,
    DegreeCap,
    Pole,
    TowerMismatch,
    NoRelation,
    Solved,
}

impl Status {
    fn name(self) -> &'static str {
        match self {
            Self::Duplicate => "duplicate",
            Self::BadLabel => "bad_label",
            Self::DegreeCap => "degree_cap",
            Self::Pole => "pole",
            Self::TowerMismatch => "tower_mismatch",
            Self::NoRelation => "no_relation",
            Self::Solved => "solved",
        }
    }
}

struct Outcome {
    status: Status,
    base_size: usize,
    root_size: usize,
    recovered: Option<i64>,
    labels_cost: Cost,
    map_cost: Cost,
    search_cost: Cost,
    verify_cost: Cost,
    audit_cost: Cost,
    stage_signature: String,
    terminal_degree: usize,
}

fn search_three(curve: Curve, q: Point, candidate: &Candidate) -> (Option<i64>, Cost, Cost) {
    let mut cost = Cost::default();
    let mut by_x = HashMap::new();
    for (i, point) in candidate.points.iter().enumerate() {
        cost.hash_calls += 1;
        by_x.insert(point.x, i);
    }
    for i in 0..candidate.points.len() {
        for j in 0..candidate.points.len() {
            if i == j {
                continue;
            } // APS coordinates must be distinct.
            for mask in 0..4 {
                cost.pair_candidates += 1;
                let s0 = if mask & 1 == 0 { 1 } else { -1 };
                let s1 = if mask & 2 == 0 { 1 } else { -1 };
                let p0 = if s0 == 1 {
                    candidate.points[i]
                } else {
                    curve.neg(candidate.points[i])
                };
                let p1 = if s1 == 1 {
                    candidate.points[j]
                } else {
                    curve.neg(candidate.points[j])
                };
                let pair = curve.add(p0, p1, &mut cost);
                if pair.infinity {
                    continue;
                }
                let Some(member) = candidate.contains_x(curve, pair.x, &mut cost) else {
                    continue;
                };
                if !member {
                    continue;
                }
                cost.hash_calls += 1;
                let Some(&k) = by_x.get(&pair.x) else {
                    continue;
                };
                if k == i || k == j {
                    continue;
                }
                for s2 in [1, -1] {
                    let p2 = if s2 == 1 {
                        candidate.points[k]
                    } else {
                        curve.neg(candidate.points[k])
                    };
                    if curve.add(pair, p2, &mut cost) != O {
                        continue;
                    }
                    let a = s0 * candidate.labels[i].0
                        + s1 * candidate.labels[j].0
                        + s2 * candidate.labels[k].0;
                    let b = s0 * candidate.labels[i].1
                        + s1 * candidate.labels[j].1
                        + s2 * candidate.labels[k].1;
                    cost.scalar_mods += 1;
                    let Some(inv_b) = curve.inv_scalar(b.rem_euclid(curve.n), &mut cost) else {
                        continue;
                    };
                    cost.scalar_mods += 1;
                    let answer = (-a * inv_b).rem_euclid(curve.n);
                    let mut verify = Cost::default();
                    assert_eq!(
                        curve.scale(answer, curve.g, &mut verify),
                        q,
                        "false relation log"
                    );
                    return (Some(answer), cost, verify);
                }
            }
        }
    }
    (None, cost, Cost::default())
}

fn gate(curve: Curve, q: Point, recipe: &dyn Recipe, subgroup_x: &HashSet<i64>) -> Outcome {
    let candidate = recipe.build(curve, q);
    let mut outcome = Outcome {
        status: Status::Duplicate,
        base_size: candidate.points.len(),
        root_size: 0,
        recovered: None,
        labels_cost: candidate.labels_cost,
        map_cost: candidate.map_cost,
        search_cost: Cost::default(),
        verify_cost: Cost::default(),
        audit_cost: Cost::default(),
        stage_signature: candidate.stage_signature(),
        terminal_degree: candidate.terminal.len().saturating_sub(1),
    };
    if candidate.points.iter().any(|point| point.infinity)
        || candidate
            .points
            .iter()
            .map(|point| point.x)
            .collect::<HashSet<_>>()
            .len()
            != candidate.points.len()
    {
        return outcome;
    }
    if candidate.terminal.is_empty()
        || candidate.terminal.last() != Some(&1)
        || candidate.stages.len() > MAX_DEPTH
        || candidate.terminal.len() - 1 > MAX_TERMINAL_DEGREE
        || candidate
            .stages
            .iter()
            .any(|stage| stage.degree() > MAX_STAGE_DEGREE)
    {
        outcome.status = Status::DegreeCap;
        return outcome;
    }
    let expected = labeled_points(curve, q, &candidate.labels, &mut outcome.audit_cost);
    if expected != candidate.points {
        outcome.status = Status::BadLabel;
        return outcome;
    }
    let actual: HashSet<i64> = candidate.points.iter().map(|point| point.x).collect();
    let mut roots = HashSet::new();
    for &x in subgroup_x {
        match candidate.contains_x(curve, x, &mut outcome.audit_cost) {
            Some(true) => {
                roots.insert(x);
            }
            Some(false) => {}
            None => {
                outcome.status = Status::Pole;
                return outcome;
            }
        }
    }
    outcome.root_size = roots.len();
    if roots != actual {
        outcome.status = Status::TowerMismatch;
        return outcome;
    }
    let (answer, search_cost, verify_cost) = search_three(curve, q, &candidate);
    outcome.status = if answer.is_some() {
        Status::Solved
    } else {
        Status::NoRelation
    };
    outcome.recovered = answer;
    outcome.search_cost = search_cost;
    outcome.verify_cost = verify_cost;
    outcome
}

fn subgroup_x(curve: Curve) -> HashSet<i64> {
    let mut result = HashSet::new();
    let mut audit = Cost::default();
    for k in 1..curve.n {
        let point = curve.scale(k, curve.g, &mut audit);
        assert!(!point.infinity);
        result.insert(point.x);
    }
    assert_eq!(result.len(), ((curve.n - 1) / 2) as usize);
    result
}

#[derive(Clone, Copy)]
struct Walk {
    point: Point,
    a: i64,
    b: i64,
}

fn rho_step(curve: Curve, q: Point, seed: i64, walk: &mut Walk, cost: &mut Cost) {
    cost.scalar_mods += 1;
    match (walk.point.x + seed).rem_euclid(3) {
        0 => {
            walk.point = curve.add(walk.point, curve.g, cost);
            cost.scalar_mods += 1;
            walk.a = (walk.a + 1).rem_euclid(curve.n);
        }
        1 => {
            walk.point = curve.add(walk.point, q, cost);
            cost.scalar_mods += 1;
            walk.b = (walk.b + 1).rem_euclid(curve.n);
        }
        _ => {
            walk.point = curve.add(walk.point, walk.point, cost);
            cost.scalar_mods += 2;
            walk.a = (2 * walk.a).rem_euclid(curve.n);
            walk.b = (2 * walk.b).rem_euclid(curve.n);
        }
    }
}

fn rho(curve: Curve, q: Point) -> (i64, Cost) {
    let mut cost = Cost::default();
    for seed in 0_i64..200 {
        cost.scalar_mods += 2;
        let a = (seed * 7 + 1).rem_euclid(curve.n);
        let b = (seed * seed + 3).rem_euclid(curve.n);
        let initial = Walk {
            point: curve.add(
                curve.scale(a, curve.g, &mut cost),
                curve.scale(b, q, &mut cost),
                &mut cost,
            ),
            a,
            b,
        };
        let mut tortoise = initial;
        let mut hare = initial;
        for _ in 0..400 {
            rho_step(curve, q, seed, &mut tortoise, &mut cost);
            rho_step(curve, q, seed, &mut hare, &mut cost);
            rho_step(curve, q, seed, &mut hare, &mut cost);
            if tortoise.point != hare.point {
                continue;
            }
            cost.scalar_mods += 2;
            let da = (tortoise.a - hare.a).rem_euclid(curve.n);
            let db = (tortoise.b - hare.b).rem_euclid(curve.n);
            if let Some(inverse) = curve.inv_scalar(db, &mut cost) {
                cost.scalar_mods += 1;
                let answer = (-da * inverse).rem_euclid(curve.n);
                if curve.scale(answer, curve.g, &mut cost) == q {
                    return (answer, cost);
                }
            }
            break;
        }
    }
    panic!("rho did not finish for Q={q:?}");
}

fn main() {
    let curve = TOY;
    let x_set = subgroup_x(curve); // Exhaustive control only, excluded from attack costs.
    let recipes: [&dyn Recipe; 3] = [&DirectTwo, &DirectThree, &DoublingOrbit];
    println!("recipe,d,status,base_size,root_size,stage_degrees,terminal_degree,recovered,label_add,label_mul,label_inv,map_mul,search_add,search_mul,search_inv,search_pairs,search_hash,search_tower_evals,search_scalar_mods,verify_add,verify_mul,verify_inv,rho_add,rho_mul,rho_inv,rho_scalar_mods,rho_hash,audit_add,audit_mul,audit_inv");
    for recipe in recipes {
        for control_d in 1..curve.n {
            let q = curve.scale(control_d, curve.g, &mut Cost::default());
            let result = gate(curve, q, recipe, &x_set);
            let (rho_answer, rho_cost) = rho(curve, q);
            assert_eq!(rho_answer, control_d);
            if let Some(answer) = result.recovered {
                assert_eq!(answer, control_d);
            }
            println!("{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}",
                recipe.name(), control_d, result.status.name(), result.base_size, result.root_size,
                result.stage_signature, result.terminal_degree, result.recovered.unwrap_or(-1),
                result.labels_cost.group_adds, result.labels_cost.field_muls, result.labels_cost.field_invs,
                result.map_cost.field_muls, result.search_cost.group_adds, result.search_cost.field_muls,
                result.search_cost.field_invs, result.search_cost.pair_candidates, result.search_cost.hash_calls,
                result.search_cost.tower_evals, result.search_cost.scalar_mods, result.verify_cost.group_adds,
                result.verify_cost.field_muls, result.verify_cost.field_invs, rho_cost.group_adds,
                rho_cost.field_muls, rho_cost.field_invs, rho_cost.scalar_mods,
                rho_cost.hash_calls, result.audit_cost.group_adds,
                result.audit_cost.field_muls, result.audit_cost.field_invs);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prime_curve_and_doubling_map() {
        let curve = TOY;
        let mut count = 1; // O
        for x in 0..curve.p {
            for y in 0..curve.p {
                if curve.fp(y * y - x * x * x - curve.a * x - curve.b) != 0 {
                    continue;
                }
                count += 1;
                let point = Point {
                    x,
                    y,
                    infinity: false,
                };
                let mut cost = Cost::default();
                let map = RationalMap::doubling(curve, &mut cost);
                let doubled = curve.add(point, point, &mut cost);
                assert!(!doubled.infinity);
                assert_eq!(map.eval(curve, x, &mut cost), Some(doubled.x));
            }
        }
        assert_eq!(count, curve.n);
        assert_eq!(curve.scale(curve.n, curve.g, &mut Cost::default()), O);
    }

    #[test]
    fn positive_and_negative_tower_controls() {
        let curve = TOY;
        let x_set = subgroup_x(curve);
        let q = curve.scale(3, curve.g, &mut Cost::default());
        let positive = gate(curve, q, &DirectTwo, &x_set);
        assert_eq!(positive.status, Status::NoRelation);
        assert_eq!((positive.base_size, positive.root_size), (2, 2));
        let solved = gate(curve, q, &DirectThree, &x_set);
        assert_eq!(solved.status, Status::Solved);
        assert_eq!(
            (solved.base_size, solved.root_size, solved.recovered),
            (3, 3, Some(3))
        );
        let negative = gate(curve, q, &DoublingOrbit, &x_set);
        assert_eq!(negative.status, Status::TowerMismatch);
        assert_eq!((negative.base_size, negative.root_size), (8, 2));
    }

    #[test]
    fn every_coordinate_target_is_checked() {
        let curve = TOY;
        let x_set = subgroup_x(curve);
        let recipes: [&dyn Recipe; 3] = [&DirectTwo, &DirectThree, &DoublingOrbit];
        for d in 1..curve.n {
            let q = curve.scale(d, curve.g, &mut Cost::default());
            for recipe in recipes {
                let result = gate(curve, q, recipe, &x_set);
                if let Some(answer) = result.recovered {
                    assert_eq!(answer, d);
                }
            }
            assert_eq!(rho(curve, q).0, d);
        }
    }
}

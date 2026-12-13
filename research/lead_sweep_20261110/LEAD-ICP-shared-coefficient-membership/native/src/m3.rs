use crate::{add_mod, inv_mod, mul_mod, sub_mod, Point};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;
use std::error::Error;
use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::ops::{Add, AddAssign};
use std::path::Path;

pub const M3_SCHEMA: &str = "shared-coefficient-membership.m3-cost/v1";
pub const EXPECTED_M3_MANIFEST_SCHEMA: &str = "shared-coefficient-membership.m3-cost-manifest/v1";
pub const WEIGHTS: [f64; 3] = [0.0, 0.1, 1.0];

#[derive(Debug, Clone, Deserialize)]
pub struct M3Manifest {
    pub schema: String,
    pub frozen_at: String,
    pub protocol: String,
    pub pr: u64,
    pub scientific_retries: u64,
    pub deterministic_exhaustive_panel: bool,
    pub curve: M3CurveSpec,
    pub arity: usize,
    pub depth: u32,
    pub terminal_c: u64,
    pub historical: M3Historical,
}

#[derive(Debug, Clone, Copy, Deserialize)]
pub struct M3CurveSpec {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Debug, Clone, Deserialize)]
pub struct M3Historical {
    pub targets: usize,
    pub sat_targets: usize,
    pub unsat_targets: usize,
    pub models_per_arm: usize,
    pub exact_model_set_matches: usize,
}

#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct Work {
    pub fadd: u64,
    pub fmul: u64,
    pub curve_candidates: u64,
    pub candidate_iterations: u64,
    pub root_scans: u64,
    pub high_level_calls: u64,
    pub target_validations: u64,
    pub comparisons: u64,
    pub inversions: u64,
    pub point_additions: u64,
    pub poly_evals: u64,
    pub poly_muls: u64,
    pub poly_subs: u64,
    pub poly_divides: u64,
    pub interpolations: u64,
    pub model_verifications: u64,
    pub model_inserts: u64,
}

impl Work {
    pub fn native_steps(&self) -> u64 {
        self.curve_candidates
            + self.candidate_iterations
            + self.root_scans
            + self.high_level_calls
            + self.target_validations
            + self.comparisons
    }

    pub fn cost(&self, weight: f64) -> f64 {
        self.fmul as f64 + weight * (self.fadd + self.native_steps()) as f64
    }

    pub fn costs(&self) -> [f64; 3] {
        WEIGHTS.map(|weight| self.cost(weight))
    }
}

impl AddAssign for Work {
    fn add_assign(&mut self, right: Self) {
        self.fadd += right.fadd;
        self.fmul += right.fmul;
        self.curve_candidates += right.curve_candidates;
        self.candidate_iterations += right.candidate_iterations;
        self.root_scans += right.root_scans;
        self.high_level_calls += right.high_level_calls;
        self.target_validations += right.target_validations;
        self.comparisons += right.comparisons;
        self.inversions += right.inversions;
        self.point_additions += right.point_additions;
        self.poly_evals += right.poly_evals;
        self.poly_muls += right.poly_muls;
        self.poly_subs += right.poly_subs;
        self.poly_divides += right.poly_divides;
        self.interpolations += right.interpolations;
        self.model_verifications += right.model_verifications;
        self.model_inserts += right.model_inserts;
    }
}

impl Add for Work {
    type Output = Self;

    fn add(self, right: Self) -> Self {
        let mut total = self;
        total += right;
        total
    }
}

#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct PhaseLedger {
    pub target_setup: Work,
    pub query: Work,
    pub recovery: Work,
    pub verification: Work,
    pub comparison: Work,
}

impl PhaseLedger {
    pub fn total(&self) -> Work {
        let mut total = self.target_setup;
        total += self.query;
        total += self.recovery;
        total += self.verification;
        total += self.comparison;
        total
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct TargetRow {
    pub arm: String,
    pub target: Point,
    pub models: Vec<Vec<u64>>,
    pub sat: bool,
    pub phases: PhaseLedger,
    pub total: Work,
    pub costs: [f64; 3],
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ArmSummary {
    pub arm: String,
    pub curve_setup: Work,
    pub targets: usize,
    pub sat_targets: usize,
    pub unsat_targets: usize,
    pub models: usize,
    pub target_phases: PhaseLedger,
    pub cold_total: Work,
    pub cold_costs: [f64; 3],
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct AaReceipt {
    pub schema: String,
    pub model_sets_equal: bool,
    pub counters_equal: bool,
    pub curve_setup_equal: bool,
    pub verdict: String,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct NegativeControl {
    pub schema: String,
    pub target: Point,
    pub original_model: Vec<u64>,
    pub mutated_model: Vec<u64>,
    pub rejected: bool,
    pub verdict: String,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct M3Summary {
    pub schema: String,
    pub manifest_frozen_at: String,
    pub manifest_protocol: String,
    pub pr: u64,
    pub arms: Vec<ArmSummary>,
    pub exact_model_set_matches: usize,
    pub historical_match: bool,
    pub aa_exact: bool,
    pub negative_control_rejected: bool,
    pub explicit_over_implicit_ratios: [f64; 3],
    pub full_band_advantage: bool,
    pub verdict: String,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct M3Output {
    pub rows: Vec<TargetRow>,
    pub summary: M3Summary,
    pub aa: AaReceipt,
    pub negative: NegativeControl,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct M3ReplayComparison {
    pub schema: String,
    pub rows_byte_equal: bool,
    pub summary_semantically_equal: bool,
    pub left_rows_per_arm: usize,
    pub right_rows_per_arm: usize,
    pub verdict: String,
}

#[derive(Clone, Copy)]
struct Spec {
    curve: M3CurveSpec,
    depth: u32,
    terminal_c: u64,
    target: Point,
}

fn add(left: u64, right: u64, p: u64, work: &mut Work) -> u64 {
    work.fadd += 1;
    add_mod(left, right, p)
}

fn sub(left: u64, right: u64, p: u64, work: &mut Work) -> u64 {
    work.fadd += 1;
    sub_mod(left, right, p)
}

fn mul(left: u64, right: u64, p: u64, work: &mut Work) -> u64 {
    work.fmul += 1;
    mul_mod(left, right, p)
}

fn pow(mut base: u64, mut exponent: u64, p: u64, work: &mut Work) -> u64 {
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = mul(result, base, p, work);
        }
        base = mul(base, base, p, work);
        exponent >>= 1;
    }
    result
}

fn inverse(value: u64, p: u64, work: &mut Work) -> Option<u64> {
    work.high_level_calls += 1;
    work.inversions += 1;
    if value == 0 {
        None
    } else {
        // Keep the same exponentiation semantics while charging every multiply.
        let _ = inv_mod(value, p);
        Some(pow(value, p - 2, p, work))
    }
}

fn on_curve(point: Point, spec: Spec, work: &mut Work) -> bool {
    work.high_level_calls += 1;
    let p = spec.curve.p;
    pow(point.y, 2, p, work)
        == add(
            add(
                pow(point.x, 3, p, work),
                mul(spec.curve.a, point.x, p, work),
                p,
                work,
            ),
            spec.curve.b,
            p,
            work,
        )
}

fn point_add(left: Option<Point>, right: Option<Point>, spec: Spec, work: &mut Work) -> Option<Point> {
    work.high_level_calls += 1;
    work.point_additions += 1;
    let (Some(left), Some(right)) = (left, right) else {
        return left.or(right);
    };
    let p = spec.curve.p;
    if left.x == right.x && add(left.y, right.y, p, work) == 0 {
        return None;
    }
    let slope = if left == right {
        let numerator = add(
            mul(3, pow(left.x, 2, p, work), p, work),
            spec.curve.a,
            p,
            work,
        );
        let denominator = inverse(mul(2, left.y, p, work), p, work)?;
        mul(numerator, denominator, p, work)
    } else {
        let numerator = sub(right.y, left.y, p, work);
        let denominator = inverse(sub(right.x, left.x, p, work), p, work)?;
        mul(numerator, denominator, p, work)
    };
    let x = sub(
        sub(pow(slope, 2, p, work), left.x, p, work),
        right.x,
        p,
        work,
    );
    let y = sub(
        mul(slope, sub(left.x, x, p, work), p, work),
        left.y,
        p,
        work,
    );
    Some(Point { x, y })
}

fn trim(polynomial: &mut Vec<u64>) {
    while polynomial.len() > 1 && polynomial.last() == Some(&0) {
        polynomial.pop();
    }
    if polynomial.is_empty() {
        polynomial.push(0);
    }
}

fn poly_eval(polynomial: &[u64], value: u64, p: u64, work: &mut Work) -> u64 {
    work.high_level_calls += 1;
    work.poly_evals += 1;
    polynomial.iter().rev().fold(0, |result, coefficient| {
        add(mul(result, value, p, work), *coefficient, p, work)
    })
}

fn poly_mul(left: &[u64], right: &[u64], p: u64, work: &mut Work) -> Vec<u64> {
    work.high_level_calls += 1;
    work.poly_muls += 1;
    let mut result = vec![0; left.len() + right.len() - 1];
    for (left_index, left_coefficient) in left.iter().enumerate() {
        for (right_index, right_coefficient) in right.iter().enumerate() {
            result[left_index + right_index] = add(
                result[left_index + right_index],
                mul(*left_coefficient, *right_coefficient, p, work),
                p,
                work,
            );
        }
    }
    trim(&mut result);
    result
}

fn poly_sub(left: &[u64], right: &[u64], p: u64, work: &mut Work) -> Vec<u64> {
    work.high_level_calls += 1;
    work.poly_subs += 1;
    let mut result = vec![0; left.len().max(right.len())];
    for (index, coefficient) in result.iter_mut().enumerate() {
        *coefficient = sub(
            *left.get(index).unwrap_or(&0),
            *right.get(index).unwrap_or(&0),
            p,
            work,
        );
    }
    trim(&mut result);
    result
}

fn poly_divide(dividend: &[u64], divisor: &[u64], p: u64, work: &mut Work) -> Result<(Vec<u64>, Vec<u64>), String> {
    work.high_level_calls += 1;
    work.poly_divides += 1;
    let mut remainder = dividend.to_vec();
    trim(&mut remainder);
    let mut divisor = divisor.to_vec();
    trim(&mut divisor);
    if divisor == [0] {
        return Err("polynomial division by zero".to_owned());
    }
    let quotient_len = remainder.len().saturating_sub(divisor.len()) + 1;
    let mut quotient = vec![0; quotient_len.max(1)];
    let divisor_inverse = inverse(*divisor.last().expect("nonempty divisor"), p, work)
        .ok_or_else(|| "noninvertible leading coefficient".to_owned())?;
    while remainder != [0] && remainder.len() >= divisor.len() {
        let shift = remainder.len() - divisor.len();
        let coefficient = mul(
            *remainder.last().expect("nonempty remainder"),
            divisor_inverse,
            p,
            work,
        );
        quotient[shift] = coefficient;
        for (index, divisor_coefficient) in divisor.iter().enumerate() {
            remainder[shift + index] = sub(
                remainder[shift + index],
                mul(coefficient, *divisor_coefficient, p, work),
                p,
                work,
            );
        }
        trim(&mut remainder);
    }
    trim(&mut quotient);
    Ok((quotient, remainder))
}

fn solve_unique(mut equations: Vec<Vec<u64>>, variables: usize, p: u64, work: &mut Work) -> Result<Vec<u64>, String> {
    work.high_level_calls += 1;
    work.interpolations += 1;
    if equations.iter().any(|row| row.len() != variables + 1) {
        return Err("malformed linear system".to_owned());
    }
    let mut pivot_row = 0;
    let mut where_column = vec![None; variables];
    for column in 0..variables {
        let Some(pivot) = (pivot_row..equations.len()).find(|row| equations[*row][column] != 0) else {
            continue;
        };
        equations.swap(pivot, pivot_row);
        let pivot_inverse = inverse(equations[pivot_row][column], p, work)
            .ok_or_else(|| "zero linear-system pivot".to_owned())?;
        for entry in &mut equations[pivot_row][column..=variables] {
            *entry = mul(*entry, pivot_inverse, p, work);
        }
        let normalized_pivot = equations[pivot_row].clone();
        for (row_index, row) in equations.iter_mut().enumerate() {
            if row_index == pivot_row || row[column] == 0 {
                continue;
            }
            let factor = row[column];
            for (entry, pivot_entry) in row[column..=variables]
                .iter_mut()
                .zip(&normalized_pivot[column..=variables])
            {
                *entry = sub(*entry, mul(factor, *pivot_entry, p, work), p, work);
            }
        }
        where_column[column] = Some(pivot_row);
        pivot_row += 1;
    }
    if equations.iter().any(|row| {
        row[..variables].iter().all(|coefficient| *coefficient == 0) && row[variables] != 0
    }) {
        return Err("inconsistent oracle interpolation".to_owned());
    }
    where_column
        .into_iter()
        .map(|row| {
            row.map(|index| equations[index][variables])
                .ok_or_else(|| "nonunique oracle interpolation".to_owned())
        })
        .collect()
}

fn insert_model(models: &mut BTreeSet<Vec<u64>>, model: Vec<u64>, work: &mut Work) {
    work.high_level_calls += 1;
    work.model_inserts += 1;
    models.insert(model);
}

fn implicit_models(spec: Spec, query: &mut Work, recovery: &mut Work) -> Result<BTreeSet<Vec<u64>>, String> {
    let p = spec.curve.p;
    let mut models = BTreeSet::new();
    for a0 in 0..p {
        for a1 in 0..p {
            for c0 in 1..p {
                query.candidate_iterations += 1;
                let a = vec![a0, a1, 1];
                if poly_eval(&a, spec.target.x, p, query) != mul(spec.target.y, c0, p, query) {
                    continue;
                }
                let a_square = poly_mul(&a, &a, p, query);
                let c_square_curve = vec![
                    mul(spec.curve.b, mul(c0, c0, p, query), p, query),
                    mul(spec.curve.a, mul(c0, c0, p, query), p, query),
                    0,
                    mul(c0, c0, p, query),
                ];
                let norm = poly_sub(&a_square, &c_square_curve, p, query);
                let (u, remainder) = poly_divide(&norm, &[sub(0, spec.target.x, p, query), 1], p, query)?;
                if remainder.iter().any(|value| *value != 0) || u.len() != 4 || u[3] != 1 {
                    continue;
                }
                let mut points = Vec::new();
                for x in 0..p {
                    query.root_scans += 1;
                    if poly_eval(&u, x, p, query) == 0 {
                        if x == spec.target.x || pow(x, 1_u64 << spec.depth, p, query) != spec.terminal_c {
                            points.clear();
                            break;
                        }
                        let y = mul(
                            sub(0, poly_eval(&a, x, p, recovery), p, recovery),
                            inverse(c0, p, recovery).expect("c0 nonzero"),
                            p,
                            recovery,
                        );
                        let point = Point { x, y };
                        if !on_curve(point, spec, recovery) {
                            points.clear();
                            break;
                        }
                        points.push(point);
                    }
                }
                if points.len() == 3 {
                    insert_model(&mut models, vec![a0, a1, c0, u[0], u[1], u[2]], recovery);
                }
            }
        }
    }
    Ok(models)
}

fn explicit_factor_points(spec: Spec, work: &mut Work) -> Vec<Point> {
    let p = spec.curve.p;
    let mut points = Vec::new();
    for x in 0..p {
        for y in 0..p {
            work.curve_candidates += 1;
            let point = Point { x, y };
            if point.x != spec.target.x
                && pow(point.x, 1_u64 << spec.depth, p, work) == spec.terminal_c
                && on_curve(point, spec, work)
            {
                points.push(point);
            }
        }
    }
    points
}

fn validate_recovered_points(points: &[Point], spec: Spec, work: &mut Work) -> Result<(), String> {
    if points.len() != 3 {
        return Err("expected exactly three recovered points".to_owned());
    }
    for (index, point) in points.iter().enumerate() {
        if point.x == spec.target.x {
            return Err("target x repeated in recovered model".to_owned());
        }
        if points[..index].iter().any(|previous| previous.x == point.x) {
            return Err("repeated root x in recovered model".to_owned());
        }
        if pow(point.x, 1_u64 << spec.depth, spec.curve.p, work) != spec.terminal_c {
            return Err("recovered root is outside terminal membership".to_owned());
        }
        if !on_curve(*point, spec, work) {
            return Err("recovered point is off curve".to_owned());
        }
    }
    let sum = point_add(
        point_add(Some(points[0]), Some(points[1]), spec, work),
        Some(points[2]),
        spec,
        work,
    );
    if sum != Some(spec.target) {
        return Err("signed group replay does not equal target".to_owned());
    }
    Ok(())
}

fn verify_model(model: &[u64], spec: Spec, work: &mut Work) -> Result<(), String> {
    work.high_level_calls += 1;
    work.model_verifications += 1;
    if model.len() != 6 {
        return Err("wrong projected model length".to_owned());
    }
    let p = spec.curve.p;
    let (a0, a1, c0) = (model[0], model[1], model[2]);
    if c0 == 0 {
        return Err("degenerate zero C chart".to_owned());
    }
    let a = vec![a0, a1, 1];
    let u = vec![model[3], model[4], model[5], 1];
    if poly_eval(&a, spec.target.x, p, work) != mul(spec.target.y, c0, p, work) {
        return Err("target chart mismatch".to_owned());
    }
    let a_square = poly_mul(&a, &a, p, work);
    let c_square_curve = vec![
        mul(spec.curve.b, mul(c0, c0, p, work), p, work),
        mul(spec.curve.a, mul(c0, c0, p, work), p, work),
        0,
        mul(c0, c0, p, work),
    ];
    let norm = poly_sub(&a_square, &c_square_curve, p, work);
    let expected = poly_mul(&[sub(0, spec.target.x, p, work), 1], &u, p, work);
    if norm != expected {
        return Err("norm factorization mismatch".to_owned());
    }
    let mut points = Vec::new();
    for x in 0..p {
        work.root_scans += 1;
        if poly_eval(&u, x, p, work) == 0 {
            let y = mul(
                sub(0, poly_eval(&a, x, p, work), p, work),
                inverse(c0, p, work).expect("nonzero C"),
                p,
                work,
            );
            points.push(Point { x, y });
        }
    }
    validate_recovered_points(&points, spec, work)
}

fn validate_target(spec: Spec, work: &mut Work) -> Result<(), String> {
    work.target_validations += 1;
    if on_curve(spec.target, spec, work) {
        Ok(())
    } else {
        Err("target is off curve".to_owned())
    }
}

fn run_implicit(spec: Spec, phases: &mut PhaseLedger) -> Result<BTreeSet<Vec<u64>>, String> {
    validate_target(spec, &mut phases.target_setup)?;
    implicit_models(spec, &mut phases.query, &mut phases.recovery)
}

fn run_explicit(spec: Spec, phases: &mut PhaseLedger) -> Result<BTreeSet<Vec<u64>>, String> {
    validate_target(spec, &mut phases.target_setup)?;
    // Factor-base setup is charged separately from the triple query.
    let mut setup = phases.target_setup;
    let points = explicit_factor_points(spec, &mut setup);
    phases.target_setup = setup;
    explicit_models_with_points(spec, points, &mut phases.query, &mut phases.recovery)
}

fn explicit_models_with_points(
    spec: Spec,
    points: Vec<Point>,
    query: &mut Work,
    recovery: &mut Work,
) -> Result<BTreeSet<Vec<u64>>, String> {
    let p = spec.curve.p;
    let target = spec.target;
    let mut models = BTreeSet::new();
    for first in 0..points.len() {
        query.candidate_iterations += 1;
        for second in first + 1..points.len() {
            query.candidate_iterations += 1;
            if points[first].x == points[second].x {
                continue;
            }
            for third in second + 1..points.len() {
                query.candidate_iterations += 1;
                if points[first].x == points[third].x || points[second].x == points[third].x {
                    continue;
                }
                let sum = point_add(
                    point_add(Some(points[first]), Some(points[second]), spec, query),
                    Some(points[third]),
                    spec,
                    query,
                );
                if sum == Some(target) {
                    let summands = [points[first], points[second], points[third]];
                    let mut equations = summands
                        .iter()
                        .map(|point| {
                            vec![1, point.x, point.y, sub(0, pow(point.x, 2, p, recovery), p, recovery)]
                        })
                        .collect::<Vec<_>>();
                    equations.push(vec![
                        1,
                        target.x,
                        sub(0, target.y, p, recovery),
                        sub(0, pow(target.x, 2, p, recovery), p, recovery),
                    ]);
                    let divisor = solve_unique(equations, 3, p, recovery)?;
                    let root_polynomial = summands.iter().fold(vec![1], |polynomial, point| {
                        poly_mul(&polynomial, &[sub(0, point.x, p, recovery), 1], p, recovery)
                    });
                    insert_model(
                        &mut models,
                        vec![
                            divisor[0],
                            divisor[1],
                            divisor[2],
                            root_polynomial[0],
                            root_polynomial[1],
                            root_polynomial[2],
                        ],
                        recovery,
                    );
                }
            }
        }
    }
    Ok(models)
}

fn curve_setup(curve: M3CurveSpec, depth: u32, terminal_c: u64, work: &mut Work) -> Result<Vec<Point>, String> {
    let mut targets = Vec::new();
    for x in 0..curve.p {
        for y in 0..curve.p {
            work.curve_candidates += 1;
            let point = Point { x, y };
            let spec = Spec { curve, depth, terminal_c, target: point };
            if on_curve(point, spec, work) {
                targets.push(point);
            }
        }
    }
    Ok(targets)
}

fn run_arm(manifest: &M3Manifest, arm: &str) -> Result<(Work, Vec<TargetRow>), String> {
    let mut setup = Work::default();
    let targets = curve_setup(manifest.curve, manifest.depth, manifest.terminal_c, &mut setup)?;
    let mut rows = Vec::new();
    for target in targets {
        let spec = Spec {
            curve: manifest.curve,
            depth: manifest.depth,
            terminal_c: manifest.terminal_c,
            target,
        };
        let mut phases = PhaseLedger::default();
        let models = match arm {
            "implicit" => run_implicit(spec, &mut phases)?,
            "explicit" => run_explicit(spec, &mut phases)?,
            _ => return Err(format!("unknown arm {arm}")),
        };
        for model in &models {
            verify_model(model, spec, &mut phases.verification)?;
        }
        phases.comparison.high_level_calls += 1;
        phases.comparison.comparisons += 1;
        let total = phases.total();
        let models = models.into_iter().collect::<Vec<_>>();
        rows.push(TargetRow {
            arm: arm.to_owned(),
            target,
            sat: !models.is_empty(),
            models,
            phases,
            total,
            costs: total.costs(),
        });
    }
    Ok((setup, rows))
}

fn summarize_arm(arm: &str, curve_setup: Work, rows: &[TargetRow]) -> ArmSummary {
    let mut target_phases = PhaseLedger::default();
    for row in rows {
        target_phases.target_setup += row.phases.target_setup;
        target_phases.query += row.phases.query;
        target_phases.recovery += row.phases.recovery;
        target_phases.verification += row.phases.verification;
        target_phases.comparison += row.phases.comparison;
    }
    let mut cold_total = curve_setup;
    cold_total += target_phases.total();
    ArmSummary {
        arm: arm.to_owned(),
        curve_setup,
        targets: rows.len(),
        sat_targets: rows.iter().filter(|row| row.sat).count(),
        unsat_targets: rows.iter().filter(|row| !row.sat).count(),
        models: rows.iter().map(|row| row.models.len()).sum(),
        target_phases,
        cold_total,
        cold_costs: cold_total.costs(),
    }
}

fn first_model(rows: &[TargetRow]) -> Option<(Point, Vec<u64>)> {
    rows.iter()
        .flat_map(|row| row.models.first().cloned().map(|model| (row.target, model)))
        .next()
}

pub fn compute_m3(manifest: &M3Manifest) -> Result<M3Output, String> {
    let (implicit_setup, implicit_rows) = run_arm(manifest, "implicit")?;
    let (explicit_setup, explicit_rows) = run_arm(manifest, "explicit")?;
    let mut exact_model_set_matches = 0;
    for (implicit, explicit) in implicit_rows.iter().zip(&explicit_rows) {
        if implicit.target != explicit.target || implicit.models != explicit.models {
            return Err(format!("model mismatch at target {:?}", implicit.target));
        }
        exact_model_set_matches += 1;
    }
    let implicit_summary = summarize_arm("implicit", implicit_setup, &implicit_rows);
    let explicit_summary = summarize_arm("explicit", explicit_setup, &explicit_rows);
    let historical_match = implicit_summary.targets == manifest.historical.targets
        && explicit_summary.targets == manifest.historical.targets
        && implicit_summary.sat_targets == manifest.historical.sat_targets
        && explicit_summary.sat_targets == manifest.historical.sat_targets
        && implicit_summary.unsat_targets == manifest.historical.unsat_targets
        && explicit_summary.unsat_targets == manifest.historical.unsat_targets
        && implicit_summary.models == manifest.historical.models_per_arm
        && explicit_summary.models == manifest.historical.models_per_arm
        && exact_model_set_matches == manifest.historical.exact_model_set_matches;
    if !historical_match {
        return Err("historical F17 panel totals mismatch".to_owned());
    }

    let (aa_setup, aa_rows) = run_arm(manifest, "implicit")?;
    let aa = AaReceipt {
        schema: "shared-coefficient-membership.m3-aa/v1".to_owned(),
        model_sets_equal: implicit_rows.iter().map(|row| &row.models).eq(aa_rows.iter().map(|row| &row.models)),
        counters_equal: implicit_rows.iter().map(|row| row.total).eq(aa_rows.iter().map(|row| row.total)),
        curve_setup_equal: implicit_setup == aa_setup,
        verdict: String::new(),
    };
    let aa_exact = aa.model_sets_equal && aa.counters_equal && aa.curve_setup_equal;
    let aa = AaReceipt {
        verdict: if aa_exact { "aa_exact" } else { "aa_mismatch" }.to_owned(),
        ..aa
    };
    if !aa_exact {
        return Err("implicit A/A counter mismatch".to_owned());
    }

    let (target, original_model) = first_model(&implicit_rows).ok_or_else(|| "no model for negative control".to_owned())?;
    let mut mutated_model = original_model.clone();
    mutated_model[0] = add_mod(mutated_model[0], 1, manifest.curve.p);
    let negative_spec = Spec {
        curve: manifest.curve,
        depth: manifest.depth,
        terminal_c: manifest.terminal_c,
        target,
    };
    let mut negative_work = Work::default();
    let rejected = verify_model(&mutated_model, negative_spec, &mut negative_work).is_err();
    let negative = NegativeControl {
        schema: "shared-coefficient-membership.m3-negative-control/v1".to_owned(),
        target,
        original_model,
        mutated_model,
        rejected,
        verdict: if rejected { "negative_control_rejected" } else { "negative_control_failed" }.to_owned(),
    };
    if !rejected {
        return Err("negative control was not rejected".to_owned());
    }

    let ratios = WEIGHTS.map(|weight| explicit_summary.cold_total.cost(weight) / implicit_summary.cold_total.cost(weight));
    let full_band_advantage = WEIGHTS
        .iter()
        .all(|weight| implicit_summary.cold_total.cost(*weight) < explicit_summary.cold_total.cost(*weight));
    let summary = M3Summary {
        schema: M3_SCHEMA.to_owned(),
        manifest_frozen_at: manifest.frozen_at.clone(),
        manifest_protocol: manifest.protocol.clone(),
        pr: manifest.pr,
        arms: vec![implicit_summary, explicit_summary],
        exact_model_set_matches,
        historical_match,
        aa_exact,
        negative_control_rejected: rejected,
        explicit_over_implicit_ratios: ratios,
        full_band_advantage,
        verdict: if full_band_advantage {
            "strict_component_advantage".to_owned()
        } else {
            "no_advantage_full_band".to_owned()
        },
    };
    let mut rows = implicit_rows;
    rows.extend(explicit_rows);
    Ok(M3Output { rows, summary, aa, negative })
}

pub fn load_m3_manifest(path: &Path) -> Result<M3Manifest, Box<dyn Error>> {
    let manifest: M3Manifest = serde_json::from_reader(BufReader::new(File::open(path)?))?;
    if manifest.schema != EXPECTED_M3_MANIFEST_SCHEMA {
        return Err(format!("unexpected m3 manifest schema {}", manifest.schema).into());
    }
    if manifest.pr != 7797
        || manifest.scientific_retries != 0
        || !manifest.deterministic_exhaustive_panel
        || manifest.curve.p != 17
        || manifest.curve.a != 2
        || manifest.curve.b != 2
        || manifest.arity != 3
        || manifest.depth != 3
        || manifest.terminal_c != 1
        || manifest.historical.targets != 18
        || manifest.historical.models_per_arm != 6
    {
        return Err("m3 frozen panel contract mismatch".into());
    }
    Ok(manifest)
}

fn create_new(path: &Path) -> Result<File, Box<dyn Error>> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    Ok(OpenOptions::new().write(true).create_new(true).open(path)?)
}

fn write_json<T: Serialize>(path: &Path, value: &T) -> Result<(), Box<dyn Error>> {
    let mut writer = BufWriter::new(create_new(path)?);
    serde_json::to_writer_pretty(&mut writer, value)?;
    writer.write_all(b"\n")?;
    writer.flush()?;
    Ok(())
}

pub fn m3_cost(
    manifest_path: &Path,
    rows_out: &Path,
    summary_out: &Path,
    aa_out: &Path,
    negative_out: &Path,
) -> Result<M3Summary, Box<dyn Error>> {
    let manifest = load_m3_manifest(manifest_path)?;
    let output = compute_m3(&manifest)?;
    let mut row_writer = BufWriter::new(create_new(rows_out)?);
    for row in &output.rows {
        serde_json::to_writer(&mut row_writer, row)?;
        row_writer.write_all(b"\n")?;
    }
    row_writer.flush()?;
    write_json(summary_out, &output.summary)?;
    write_json(aa_out, &output.aa)?;
    write_json(negative_out, &output.negative)?;
    Ok(output.summary)
}

fn read_rows(path: &Path) -> Result<Vec<TargetRow>, Box<dyn Error>> {
    let reader = BufReader::new(File::open(path)?);
    let mut rows = Vec::new();
    for line in reader.lines() {
        let line = line?;
        if !line.trim().is_empty() {
            rows.push(serde_json::from_str(&line)?);
        }
    }
    Ok(rows)
}

pub fn compare_m3_replay(
    left_rows: &Path,
    right_rows: &Path,
    left_summary: &Path,
    right_summary: &Path,
    out: &Path,
) -> Result<M3ReplayComparison, Box<dyn Error>> {
    let rows_byte_equal = std::fs::read(left_rows)? == std::fs::read(right_rows)?;
    let left: M3Summary = serde_json::from_reader(BufReader::new(File::open(left_summary)?))?;
    let right: M3Summary = serde_json::from_reader(BufReader::new(File::open(right_summary)?))?;
    let summary_semantically_equal = left == right;
    let left_rows = read_rows(left_rows)?;
    let right_rows = read_rows(right_rows)?;
    let left_rows_per_arm = left_rows.iter().filter(|row| row.arm == "implicit").count();
    let right_rows_per_arm = right_rows.iter().filter(|row| row.arm == "implicit").count();
    let left_explicit = left_rows.iter().filter(|row| row.arm == "explicit").count();
    let right_explicit = right_rows.iter().filter(|row| row.arm == "explicit").count();
    let matches = rows_byte_equal
        && summary_semantically_equal
        && left_rows_per_arm == 18
        && right_rows_per_arm == 18
        && left_explicit == 18
        && right_explicit == 18;
    let comparison = M3ReplayComparison {
        schema: "shared-coefficient-membership.m3-replay-comparison/v1".to_owned(),
        rows_byte_equal,
        summary_semantically_equal,
        left_rows_per_arm,
        right_rows_per_arm,
        verdict: if matches { "replay_match" } else { "replay_mismatch" }.to_owned(),
    };
    write_json(out, &comparison)?;
    if !matches {
        return Err("m3 deterministic replay mismatch".into());
    }
    Ok(comparison)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn manifest() -> M3Manifest {
        M3Manifest {
            schema: EXPECTED_M3_MANIFEST_SCHEMA.to_owned(),
            frozen_at: "test".to_owned(),
            protocol: "test".to_owned(),
            pr: 7797,
            scientific_retries: 0,
            deterministic_exhaustive_panel: true,
            curve: M3CurveSpec { p: 17, a: 2, b: 2 },
            arity: 3,
            depth: 3,
            terminal_c: 1,
            historical: M3Historical {
                targets: 18,
                sat_targets: 6,
                unsat_targets: 12,
                models_per_arm: 6,
                exact_model_set_matches: 18,
            },
        }
    }

    #[test]
    fn historical_panel_and_controls_match() {
        let output = compute_m3(&manifest()).unwrap();
        assert_eq!(output.summary.exact_model_set_matches, 18);
        assert_eq!(output.summary.arms[0].sat_targets, 6);
        assert_eq!(output.summary.arms[0].unsat_targets, 12);
        assert_eq!(output.summary.arms[0].models, 6);
        assert_eq!(output.summary.arms[1].models, 6);
        assert!(output.summary.aa_exact);
        assert!(output.summary.negative_control_rejected);
    }

    #[test]
    fn work_reconciles_native_steps_and_phase_totals() {
        let output = compute_m3(&manifest()).unwrap();
        for arm in output.summary.arms {
            let total = arm.cold_total;
            assert_eq!(total, arm.curve_setup + arm.target_phases.total());
            assert_eq!(
                total.native_steps(),
                total.curve_candidates
                    + total.candidate_iterations
                    + total.root_scans
                    + total.high_level_calls
                    + total.target_validations
                    + total.comparisons
            );
        }
    }

    #[test]
    fn degenerate_and_repeated_root_controls_reject() {
        let manifest = manifest();
        let output = compute_m3(&manifest).unwrap();
        let (target, model) = first_model(&output.rows).unwrap();
        let spec = Spec {
            curve: manifest.curve,
            depth: manifest.depth,
            terminal_c: manifest.terminal_c,
            target,
        };
        let mut work = Work::default();
        let mut zero_c = model.clone();
        zero_c[2] = 0;
        assert!(verify_model(&zero_c, spec, &mut work).is_err());
        let points = [Point { x: 1, y: 2 }, Point { x: 1, y: 3 }, Point { x: 2, y: 4 }];
        assert!(validate_recovered_points(&points, spec, &mut work).is_err());
    }
}

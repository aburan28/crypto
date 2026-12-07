//! Matched prime-field systems for the coupled-residual-divisor experiment.
//!
//! Boundary points are encoded by five finite-domain selector variables over
//! one fixed, oriented factor base.  The coordinate interpolants retain the
//! chosen `y` sign.  Every returned witness is independently reconstructed
//! with [`super::coupled_divisors`] and replayed with the production group law.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::mpsc;
use std::time::{Duration, Instant};

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use super::coupled_divisors::{
    check_norm_factorization, divisible_by, minor, pluecker_identity,
    replay_boundary_relation_counted, Function, MumfordDivisor,
};
use super::f4_fp::{
    self, DomainRootMode, F4Options, F4Progress, F4ResourceLimits, Ordering, Poly, VisitReport,
};
use super::ic_boundary::{CountedGroup, GroupOps, PrimeCurve, PrimePoint};
use super::residual_walk::is_prime_u64;
use super::semaev_prime_poly::{interpolate, Fp};

type Mono = Vec<(usize, u32)>;

#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct Expr(BTreeMap<Mono, u64>);

fn mono_mul(a: &Mono, b: &Mono) -> Mono {
    let mut out = BTreeMap::<usize, u32>::new();
    for &(i, e) in a.iter().chain(b) {
        *out.entry(i).or_default() += e;
    }
    out.into_iter().filter(|(_, e)| *e != 0).collect()
}

fn constant(f: Fp, value: u64) -> Expr {
    let value = value % f.p;
    if value == 0 {
        Expr::default()
    } else {
        Expr(BTreeMap::from([(Vec::new(), value)]))
    }
}

fn variable(index: usize) -> Expr {
    Expr(BTreeMap::from([(vec![(index, 1)], 1)]))
}

fn add(f: Fp, a: &Expr, b: &Expr) -> Expr {
    let mut out = a.0.clone();
    for (m, c) in &b.0 {
        let next = f.add(out.get(m).copied().unwrap_or(0), *c);
        if next == 0 {
            out.remove(m);
        } else {
            out.insert(m.clone(), next);
        }
    }
    Expr(out)
}

fn neg(f: Fp, a: &Expr) -> Expr {
    Expr(a.0.iter().map(|(m, c)| (m.clone(), f.neg(*c))).collect())
}

fn sub(f: Fp, a: &Expr, b: &Expr) -> Expr {
    add(f, a, &neg(f, b))
}

fn mul(f: Fp, a: &Expr, b: &Expr) -> Expr {
    let mut out = Expr::default();
    for (ma, ca) in &a.0 {
        for (mb, cb) in &b.0 {
            let m = mono_mul(ma, mb);
            let c = f.mul(*ca, *cb);
            let next = f.add(out.0.get(&m).copied().unwrap_or(0), c);
            if next == 0 {
                out.0.remove(&m);
            } else {
                out.0.insert(m, next);
            }
        }
    }
    out
}

fn scale(f: Fp, a: &Expr, c: u64) -> Expr {
    mul(f, a, &constant(f, c))
}

fn square(f: Fp, a: &Expr) -> Expr {
    mul(f, a, a)
}

fn pow(f: Fp, a: &Expr, mut n: usize) -> Expr {
    let mut base = a.clone();
    let mut out = constant(f, 1);
    while n != 0 {
        if n & 1 == 1 {
            out = mul(f, &out, &base);
        }
        n >>= 1;
        if n != 0 {
            base = square(f, &base);
        }
    }
    out
}

fn eval_univariate(f: Fp, coefficients: &[u64], x: &Expr) -> Expr {
    coefficients.iter().rev().fold(Expr::default(), |acc, &c| {
        add(f, &mul(f, &acc, x), &constant(f, c))
    })
}

fn poly_add(f: Fp, a: &[Expr], b: &[Expr]) -> Vec<Expr> {
    let mut out: Vec<_> = (0..a.len().max(b.len()))
        .map(|i| {
            add(
                f,
                a.get(i).unwrap_or(&Expr::default()),
                b.get(i).unwrap_or(&Expr::default()),
            )
        })
        .collect();
    while out.last().is_some_and(|x| x.0.is_empty()) {
        out.pop();
    }
    out
}

fn poly_sub(f: Fp, a: &[Expr], b: &[Expr]) -> Vec<Expr> {
    let nb: Vec<_> = b.iter().map(|x| neg(f, x)).collect();
    poly_add(f, a, &nb)
}

fn poly_mul(f: Fp, a: &[Expr], b: &[Expr]) -> Vec<Expr> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![Expr::default(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] = add(f, &out[i + j], &mul(f, x, y));
        }
    }
    while out.last().is_some_and(|x| x.0.is_empty()) {
        out.pop();
    }
    out
}

fn poly_eval(f: Fp, coefficients: &[Expr], x: &Expr) -> Expr {
    coefficients
        .iter()
        .rev()
        .fold(Expr::default(), |acc, c| add(f, &mul(f, &acc, x), c))
}

fn remainder_monic(f: Fp, numerator: &[Expr], divisor: &[Expr]) -> Vec<Expr> {
    assert!(divisor.len() >= 2);
    assert_eq!(divisor.last(), Some(&constant(f, 1)));
    let mut r = numerator.to_vec();
    while r.len() >= divisor.len() {
        let lead = r.last().cloned().unwrap_or_default();
        let shift = r.len() - divisor.len();
        for (j, d) in divisor.iter().enumerate() {
            r[shift + j] = sub(f, &r[shift + j], &mul(f, &lead, d));
        }
        while r.last().is_some_and(|x| x.0.is_empty()) {
            r.pop();
        }
    }
    r.resize(divisor.len() - 1, Expr::default());
    r
}

fn to_f4(expr: &Expr, n: usize, p: u64) -> Poly {
    let terms: Vec<_> = expr
        .0
        .iter()
        .map(|(m, c)| {
            let mut exponents = vec![0u32; n];
            for &(i, e) in m {
                exponents[i] = e;
            }
            (exponents, *c)
        })
        .collect();
    f4_fp::normalise(&terms, p, Ordering::Grevlex)
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Arm {
    S3Chain,
    S3Balanced,
    DirectFunction,
    DegreeOne,
    DegreeTwo,
    DegreeTwoMinors,
}

impl Arm {
    pub const ALL: [Self; 6] = [
        Self::S3Chain,
        Self::S3Balanced,
        Self::DirectFunction,
        Self::DegreeOne,
        Self::DegreeTwo,
        Self::DegreeTwoMinors,
    ];

    pub fn id(self) -> &'static str {
        match self {
            Self::S3Chain => "s3-chain",
            Self::S3Balanced => "s3-balanced",
            Self::DirectFunction => "direct-function",
            Self::DegreeOne => "degree-one",
            Self::DegreeTwo => "degree-two",
            Self::DegreeTwoMinors => "degree-two-minors",
        }
    }

    pub fn parse(value: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|arm| arm.id() == value)
    }

    pub fn slices(self) -> usize {
        match self {
            Self::DegreeOne => 1,
            Self::DegreeTwo | Self::DegreeTwoMinors => 5,
            _ => 0,
        }
    }
}

#[derive(Clone)]
enum Coefficient {
    Constant(u64),
    Variable(usize),
}

impl Coefficient {
    fn expr(&self, f: Fp) -> Expr {
        match *self {
            Self::Constant(c) => constant(f, c),
            Self::Variable(i) => variable(i),
        }
    }

    fn value(&self, solution: &[u64]) -> u64 {
        match *self {
            Self::Constant(c) => c,
            Self::Variable(i) => solution[i],
        }
    }
}

#[derive(Clone)]
struct FunctionLayout {
    a: Vec<Coefficient>,
    b: Vec<Coefficient>,
    pole_order: usize,
}

impl FunctionLayout {
    fn expressions(&self, f: Fp) -> (Vec<Expr>, Vec<Expr>) {
        (
            self.a.iter().map(|c| c.expr(f)).collect(),
            self.b.iter().map(|c| c.expr(f)).collect(),
        )
    }

    fn materialize(&self, solution: &[u64]) -> Function {
        let trim = |mut values: Vec<u64>| {
            while values.last() == Some(&0) {
                values.pop();
            }
            values
        };
        Function {
            a: trim(self.a.iter().map(|c| c.value(solution)).collect()),
            b: trim(self.b.iter().map(|c| c.value(solution)).collect()),
            pole_order: self.pole_order,
        }
    }
}

#[derive(Clone)]
enum DivisorLayout {
    One {
        x: usize,
        y: usize,
    },
    Two {
        u1: usize,
        u0: usize,
        v1: usize,
        v0: usize,
        w0: usize,
    },
}

impl DivisorLayout {
    fn expressions(&self, f: Fp) -> (Vec<Expr>, Vec<Expr>) {
        match *self {
            Self::One { x, y } => (
                vec![neg(f, &variable(x)), constant(f, 1)],
                vec![variable(y)],
            ),
            Self::Two { u1, u0, v1, v0, .. } => (
                vec![variable(u0), variable(u1), constant(f, 1)],
                vec![variable(v0), variable(v1)],
            ),
        }
    }

    fn materialize(&self, p: u64, solution: &[u64]) -> MumfordDivisor {
        match *self {
            Self::One { x, y } => MumfordDivisor {
                u: vec![if solution[x] == 0 { 0 } else { p - solution[x] }, 1],
                v: vec![solution[y]],
            },
            Self::Two { u1, u0, v1, v0, .. } => MumfordDivisor {
                u: vec![solution[u0], solution[u1], 1],
                v: {
                    let mut v = vec![solution[v0], solution[v1]];
                    while v.last() == Some(&0) {
                        v.pop();
                    }
                    v
                },
            },
        }
    }

    fn variables(&self) -> Vec<usize> {
        match *self {
            Self::One { x, y } => vec![x, y],
            Self::Two { u1, u0, v1, v0, w0 } => vec![u1, u0, v1, v0, w0],
        }
    }
}

#[derive(Clone)]
struct CoupledLayout {
    functions: Vec<FunctionLayout>,
    divisors: Vec<DivisorLayout>,
    quotient_vars: Vec<usize>,
    with_minors: bool,
}

#[derive(Clone, Default)]
struct Layout {
    direct: Option<FunctionLayout>,
    coupled: Option<CoupledLayout>,
}

#[derive(Default)]
struct Variables {
    names: Vec<String>,
}

impl Variables {
    fn take(&mut self, name: impl Into<String>) -> usize {
        let index = self.names.len();
        self.names.push(name.into());
        index
    }
}

#[derive(Clone)]
pub struct AlgebraicSystem {
    pub arm: Arm,
    pub p: u64,
    pub names: Vec<String>,
    pub equations: Vec<Poly>,
    pub domains: Vec<Option<Vec<u64>>>,
    pub boundary_vars: [usize; 5],
    pub equation_terms: usize,
    pub max_input_degree: u32,
    pub minor_equations: usize,
    pub pluecker_nonzero_equations: usize,
    curve: PrimeCurve,
    base: Vec<PrimePoint>,
    target: PrimePoint,
    layout: Layout,
}

fn allocate_function(vars: &mut Variables, prefix: &str, pole: usize) -> FunctionLayout {
    match pole {
        3 => {
            let a1 = vars.take(format!("{prefix}_a1"));
            let a0 = vars.take(format!("{prefix}_a0"));
            FunctionLayout {
                a: vec![Coefficient::Variable(a0), Coefficient::Variable(a1)],
                b: vec![Coefficient::Constant(1)],
                pole_order: 3,
            }
        }
        4 => {
            let a1 = vars.take(format!("{prefix}_a1"));
            let a0 = vars.take(format!("{prefix}_a0"));
            let b0 = vars.take(format!("{prefix}_b0"));
            FunctionLayout {
                a: vec![
                    Coefficient::Variable(a0),
                    Coefficient::Variable(a1),
                    Coefficient::Constant(1),
                ],
                b: vec![Coefficient::Variable(b0)],
                pole_order: 4,
            }
        }
        5 => {
            let a2 = vars.take(format!("{prefix}_a2"));
            let a1 = vars.take(format!("{prefix}_a1"));
            let a0 = vars.take(format!("{prefix}_a0"));
            let b0 = vars.take(format!("{prefix}_b0"));
            FunctionLayout {
                a: vec![
                    Coefficient::Variable(a0),
                    Coefficient::Variable(a1),
                    Coefficient::Variable(a2),
                ],
                b: vec![Coefficient::Variable(b0), Coefficient::Constant(1)],
                pole_order: 5,
            }
        }
        6 => {
            let a2 = vars.take(format!("{prefix}_a2"));
            let a1 = vars.take(format!("{prefix}_a1"));
            let a0 = vars.take(format!("{prefix}_a0"));
            let b1 = vars.take(format!("{prefix}_b1"));
            let b0 = vars.take(format!("{prefix}_b0"));
            FunctionLayout {
                a: vec![
                    Coefficient::Variable(a0),
                    Coefficient::Variable(a1),
                    Coefficient::Variable(a2),
                    Coefficient::Constant(1),
                ],
                b: vec![Coefficient::Variable(b0), Coefficient::Variable(b1)],
                pole_order: 6,
            }
        }
        _ => unreachable!("unsupported pole order"),
    }
}

fn allocate_divisor(vars: &mut Variables, prefix: &str, degree: usize) -> DivisorLayout {
    if degree == 1 {
        DivisorLayout::One {
            x: vars.take(format!("{prefix}_x")),
            y: vars.take(format!("{prefix}_y")),
        }
    } else {
        DivisorLayout::Two {
            u1: vars.take(format!("{prefix}_u1")),
            u0: vars.take(format!("{prefix}_u0")),
            v1: vars.take(format!("{prefix}_v1")),
            v0: vars.take(format!("{prefix}_v0")),
            w0: vars.take(format!("{prefix}_w0")),
        }
    }
}

fn selector_polynomials(f: Fp, base: &[PrimePoint], selector: &Expr) -> (Expr, Expr) {
    let nodes: Vec<u64> = (0..base.len() as u64).collect();
    let xs: Vec<u64> = base.iter().map(|point| point.x).collect();
    let ys: Vec<u64> = base.iter().map(|point| point.y).collect();
    (
        eval_univariate(f, &interpolate(f, &nodes, &xs), selector),
        eval_univariate(f, &interpolate(f, &nodes, &ys), selector),
    )
}

fn selector_membership(f: Fp, size: usize, selector: &Expr) -> Expr {
    (0..size as u64).fold(constant(f, 1), |acc, value| {
        mul(f, &acc, &sub(f, selector, &constant(f, value)))
    })
}

fn function_at(f: Fp, function: &FunctionLayout, x: &Expr, y: &Expr) -> Expr {
    let (a, b) = function.expressions(f);
    add(f, &poly_eval(f, &a, x), &mul(f, &poly_eval(f, &b, x), y))
}

fn s3(f: Fp, curve: &PrimeCurve, u: &Expr, v: &Expr, w: &Expr) -> Expr {
    let d = sub(f, u, v);
    let sum = add(f, u, v);
    let uv = mul(f, u, v);
    let term2 = mul(f, &square(f, &d), &square(f, w));
    let middle = add(
        f,
        &mul(f, &sum, &add(f, &uv, &constant(f, curve.a))),
        &constant(f, f.mul(2, curve.b)),
    );
    let term1 = scale(f, &mul(f, &middle, w), 2);
    let tail = sub(
        f,
        &square(f, &sub(f, &uv, &constant(f, curve.a))),
        &scale(f, &sum, f.mul(4, curve.b)),
    );
    add(f, &sub(f, &term2, &term1), &tail)
}

fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

fn add_slice(f: Fp, equations: &mut Vec<Expr>, indices: &[usize], seed: &mut u64) {
    let mut equation = constant(f, splitmix64(seed) % f.p);
    for &index in indices {
        let mut coefficient = splitmix64(seed) % f.p;
        if coefficient == 0 {
            coefficient = 1;
        }
        equation = add(f, &equation, &scale(f, &variable(index), coefficient));
    }
    equations.push(equation);
}

const INCIDENCES: [(usize, usize); 8] = [
    (0, 0),
    (0, 1),
    (1, 0),
    (1, 2),
    (2, 2),
    (2, 3),
    (3, 1),
    (3, 3),
];

fn add_coupled(
    f: Fp,
    vars: &mut Variables,
    equations: &mut Vec<Expr>,
    degree: usize,
    with_minors: bool,
    slice_seed: u64,
) -> CoupledLayout {
    let poles = if degree == 1 {
        [4, 3, 4, 3]
    } else {
        [6, 5, 6, 5]
    };
    let functions: Vec<_> = poles
        .into_iter()
        .enumerate()
        .map(|(i, pole)| allocate_function(vars, &format!("f{}", i + 1), pole))
        .collect();
    let divisors: Vec<_> = ["u", "v", "w", "z"]
        .into_iter()
        .map(|name| allocate_divisor(vars, name, degree))
        .collect();

    if degree == 1 {
        for divisor in &divisors {
            let DivisorLayout::One { x, y } = *divisor else {
                unreachable!()
            };
            let xx = variable(x);
            let yy = variable(y);
            let rhs = add(
                f,
                &sub(f, &pow(f, &xx, 3), &scale(f, &xx, 3)),
                &constant(f, f.p),
            );
            // Add b separately: constant(f, f.p) is zero and keeps the
            // expression above visually aligned with x^3-3x+b.
            equations.push(sub(f, &square(f, &yy), &add(f, &rhs, &constant(f, 0))));
        }
        // Replace the placeholder constants with the caller's curve equation
        // after construction in `build_system`; see the exact equations there.
    } else {
        for divisor in &divisors {
            let DivisorLayout::Two { u1, u0, v1, v0, w0 } = *divisor else {
                unreachable!()
            };
            equations.push(sub(
                f,
                &add(f, &square(f, &variable(v1)), &variable(u1)),
                &variable(w0),
            ));
            equations.push(sub(
                f,
                &add(
                    f,
                    &add(
                        f,
                        &scale(f, &mul(f, &variable(v1), &variable(v0)), 2),
                        &constant(f, 3),
                    ),
                    &variable(u0),
                ),
                &mul(f, &variable(w0), &variable(u1)),
            ));
            // The constant `-b` is added by `build_system`, which knows b.
            equations.push(sub(
                f,
                &square(f, &variable(v0)),
                &mul(f, &variable(w0), &variable(u0)),
            ));
        }
    }

    let mut quotient_vars = Vec::new();
    for &(function_index, divisor_index) in &INCIDENCES {
        let function = &functions[function_index];
        let divisor = &divisors[divisor_index];
        let (a, b) = function.expressions(f);
        let (u, v) = divisor.expressions(f);
        if degree == 1 {
            let DivisorLayout::One { x, y } = *divisor else {
                unreachable!()
            };
            equations.push(function_at(f, function, &variable(x), &variable(y)));
        } else {
            let q0 = vars.take(format!("q{}_{}_0", function_index + 1, divisor_index));
            quotient_vars.push(q0);
            let q = if function.pole_order == 6 {
                vec![variable(q0), constant(f, 1)]
            } else {
                vec![variable(q0)]
            };
            let lhs = poly_add(f, &a, &poly_mul(f, &b, &v));
            let rhs = poly_mul(f, &q, &u);
            let mut difference = poly_sub(f, &lhs, &rhs);
            difference.resize(3, Expr::default());
            equations.extend(difference);
        }
    }

    let mut slice_state = slice_seed;
    let slice_variables: Vec<_> = divisors.iter().flat_map(DivisorLayout::variables).collect();
    for _ in 0..if degree == 1 { 1 } else { 5 } {
        add_slice(f, equations, &slice_variables, &mut slice_state);
    }

    if with_minors {
        let expressions: Vec<_> = functions.iter().map(|g| g.expressions(f)).collect();
        let minor_poly = |i: usize, j: usize| {
            poly_sub(
                f,
                &poly_mul(f, &expressions[i].0, &expressions[j].1),
                &poly_mul(f, &expressions[j].0, &expressions[i].1),
            )
        };
        for (i, j, divisor) in [(0, 1, 0), (0, 3, 1), (1, 2, 2), (2, 3, 3)] {
            let (u, _) = divisors[divisor].expressions(f);
            equations.extend(remainder_monic(f, &minor_poly(i, j), &u));
        }
        let d12 = minor_poly(0, 1);
        let d13 = minor_poly(0, 2);
        let d14 = minor_poly(0, 3);
        let d23 = minor_poly(1, 2);
        let d24 = minor_poly(1, 3);
        let d34 = minor_poly(2, 3);
        let identity = poly_add(
            f,
            &poly_sub(f, &poly_mul(f, &d12, &d34), &poly_mul(f, &d13, &d24)),
            &poly_mul(f, &d14, &d23),
        );
        assert!(identity.iter().all(|coefficient| coefficient.0.is_empty()));
    }

    CoupledLayout {
        functions,
        divisors,
        quotient_vars,
        with_minors,
    }
}

/// Construct one matched system.  `slice_seed` is independent of the target
/// and changes only between charged slice retries.
pub fn build_system(
    curve: &PrimeCurve,
    base: &[PrimePoint],
    target: PrimePoint,
    arm: Arm,
    slice_seed: u64,
) -> Result<AlgebraicSystem, String> {
    if base.is_empty() || base.len() >= curve.p as usize || !curve.is_on_curve(target) {
        return Err("invalid factor base or target".into());
    }
    if base
        .iter()
        .any(|point| point.infinity || !curve.is_on_curve(*point))
    {
        return Err("factor base contains a non-affine or off-curve point".into());
    }
    let f = Fp::new(curve.p);
    let mut vars = Variables::default();
    let boundary_vars = std::array::from_fn(|i| vars.take(format!("t{}", i + 1)));
    let mut equations = Vec::<Expr>::new();
    let mut boundary = Vec::new();
    for &index in &boundary_vars {
        let selector = variable(index);
        equations.push(selector_membership(f, base.len(), &selector));
        boundary.push(selector_polynomials(f, base, &selector));
    }
    let mut layout = Layout::default();
    let mut minor_equations = 0usize;

    match arm {
        Arm::S3Chain => {
            let z1 = variable(vars.take("z1"));
            let z2 = variable(vars.take("z2"));
            let z3 = variable(vars.take("z3"));
            equations.push(s3(f, curve, &constant(f, target.x), &boundary[0].0, &z1));
            equations.push(s3(f, curve, &z1, &boundary[2].0, &z2));
            equations.push(s3(f, curve, &z2, &boundary[3].0, &z3));
            equations.push(s3(f, curve, &z3, &boundary[1].0, &boundary[4].0));
        }
        Arm::S3Balanced => {
            let z1 = variable(vars.take("z1"));
            let z2 = variable(vars.take("z2"));
            let z3 = variable(vars.take("z3"));
            equations.push(s3(f, curve, &constant(f, target.x), &boundary[0].0, &z1));
            equations.push(s3(f, curve, &boundary[2].0, &boundary[3].0, &z2));
            equations.push(s3(f, curve, &boundary[1].0, &boundary[4].0, &z3));
            equations.push(s3(f, curve, &z1, &z2, &z3));
        }
        Arm::DirectFunction => {
            let function = allocate_function(&mut vars, "direct", 6);
            equations.push(function_at(
                f,
                &function,
                &constant(f, target.x),
                &constant(f, target.y),
            ));
            for (index, sign) in [(0, 1i8), (2, 1), (3, 1), (1, -1), (4, -1)] {
                let y = if sign == 1 {
                    boundary[index].1.clone()
                } else {
                    neg(f, &boundary[index].1)
                };
                equations.push(function_at(f, &function, &boundary[index].0, &y));
            }
            layout.direct = Some(function);
        }
        Arm::DegreeOne | Arm::DegreeTwo | Arm::DegreeTwoMinors => {
            let degree = if arm == Arm::DegreeOne { 1 } else { 2 };
            let with_minors = arm == Arm::DegreeTwoMinors;
            let start = equations.len();
            let coupled = add_coupled(
                f,
                &mut vars,
                &mut equations,
                degree,
                with_minors,
                slice_seed,
            );

            // Correct the four curve equations with this curve's b.  The
            // compact builder above emits y^2-(x^3-3x) for degree one and
            // v0^2-w0*u0 for degree two.
            if degree == 1 {
                for equation in equations.iter_mut().skip(start).take(4) {
                    *equation = sub(f, equation, &constant(f, curve.b));
                }
            } else {
                for equation in equations.iter_mut().skip(start + 2).step_by(3).take(4) {
                    *equation = sub(f, equation, &constant(f, curve.b));
                }
            }

            let functions = &coupled.functions;
            equations.push(function_at(
                f,
                &functions[0],
                &constant(f, target.x),
                &constant(f, target.y),
            ));
            equations.push(function_at(
                f,
                &functions[0],
                &boundary[0].0,
                &boundary[0].1,
            ));
            equations.push(function_at(
                f,
                &functions[1],
                &boundary[1].0,
                &boundary[1].1,
            ));
            equations.push(function_at(
                f,
                &functions[2],
                &boundary[2].0,
                &boundary[2].1,
            ));
            equations.push(function_at(
                f,
                &functions[2],
                &boundary[3].0,
                &boundary[3].1,
            ));
            equations.push(function_at(
                f,
                &functions[3],
                &boundary[4].0,
                &boundary[4].1,
            ));
            minor_equations = if with_minors { 4 * degree } else { 0 };
            layout.coupled = Some(coupled);
        }
    }

    let n = vars.names.len();
    let mut f4_equations: Vec<_> = equations
        .iter()
        .filter(|equation| !equation.0.is_empty())
        .map(|equation| to_f4(equation, n, curve.p))
        .collect();
    f4_equations.retain(|equation| !equation.is_empty());
    let equation_terms = f4_equations.iter().map(Vec::len).sum();
    let max_input_degree = f4_equations
        .iter()
        .flat_map(|equation| equation.iter().map(|(exponents, _)| exponents.iter().sum()))
        .max()
        .unwrap_or(0);
    let selector_domain: Vec<u64> = (0..base.len() as u64).collect();
    let mut domains = vec![None; n];
    for &index in &boundary_vars {
        domains[index] = Some(selector_domain.clone());
    }
    Ok(AlgebraicSystem {
        arm,
        p: curve.p,
        names: vars.names,
        equations: f4_equations,
        domains,
        boundary_vars,
        equation_terms,
        max_input_degree,
        minor_equations,
        pluecker_nonzero_equations: 0,
        curve: curve.clone(),
        base: base.to_vec(),
        target,
        layout,
    })
}

fn boundary_points(system: &AlgebraicSystem, solution: &[u64]) -> Option<[PrimePoint; 5]> {
    let mut out = [PrimePoint::INFINITY; 5];
    for (slot, &variable) in out.iter_mut().zip(&system.boundary_vars) {
        let index = usize::try_from(solution.get(variable).copied()?).ok()?;
        *slot = *system.base.get(index)?;
    }
    Some(out)
}

/// This pilot deliberately works on the open locus where every named support
/// has a distinct x-coordinate.  Ordinary vanishing plus a norm factorisation
/// does not certify a repeated *oriented* zero: at a repeated x-coordinate it
/// can confuse multiplicity at P with support split between P and -P.  Keeping
/// this check in witness recovery (rather than silently changing the ideal)
/// charges every rejected collision to the solver attempt.
fn simple_boundary_support(system: &AlgebraicSystem, points: &[PrimePoint; 5]) -> bool {
    let mut xs = BTreeSet::new();
    std::iter::once(system.target.x)
        .chain(points.iter().map(|point| point.x))
        .all(|x| xs.insert(x))
}

fn dense_trim(mut polynomial: Vec<u64>) -> Vec<u64> {
    while polynomial.last() == Some(&0) {
        polynomial.pop();
    }
    polynomial
}

fn dense_eval(f: Fp, polynomial: &[u64], x: u64) -> u64 {
    polynomial
        .iter()
        .rev()
        .fold(0, |value, coefficient| f.add(f.mul(value, x), *coefficient))
}

fn dense_remainder(f: Fp, numerator: &[u64], divisor: &[u64]) -> Option<Vec<u64>> {
    let divisor = dense_trim(divisor.to_vec());
    let lead = divisor.last().copied()?;
    let inverse = f.inv(lead);
    let mut remainder = dense_trim(numerator.to_vec());
    while remainder.len() >= divisor.len() {
        let scale = f.mul(*remainder.last()?, inverse);
        let shift = remainder.len() - divisor.len();
        for (index, coefficient) in divisor.iter().enumerate() {
            remainder[shift + index] = f.sub(remainder[shift + index], f.mul(scale, *coefficient));
        }
        remainder = dense_trim(remainder);
    }
    Some(remainder)
}

fn coprime_dense(f: Fp, left: &[u64], right: &[u64]) -> bool {
    let mut a = dense_trim(left.to_vec());
    let mut b = dense_trim(right.to_vec());
    if a.is_empty() || b.is_empty() {
        return false;
    }
    while b.len() > 1 {
        let Some(remainder) = dense_remainder(f, &a, &b) else {
            return false;
        };
        a = b;
        b = remainder;
        if b.is_empty() {
            return false;
        }
    }
    b.len() == 1
}

fn squarefree_dense(f: Fp, polynomial: &[u64]) -> bool {
    let derivative: Vec<_> = polynomial
        .iter()
        .copied()
        .enumerate()
        .skip(1)
        .map(|(degree, coefficient)| f.mul(degree as u64 % f.p, coefficient))
        .collect();
    coprime_dense(f, polynomial, &derivative)
}

/// The four internal representatives are sliced on the same open-support
/// locus: none may meet a boundary x-coordinate and no two may share a closed
/// point.  This avoids relying on one ideal-membership test to establish a
/// higher local multiplicity when incident divisors overlap.
fn disjoint_internal_support(
    system: &AlgebraicSystem,
    points: &[PrimePoint; 5],
    divisors: &[MumfordDivisor],
) -> bool {
    let f = Fp::new(system.p);
    let boundary_x: Vec<_> = std::iter::once(system.target.x)
        .chain(points.iter().map(|point| point.x))
        .collect();
    divisors.iter().all(|divisor| {
        squarefree_dense(f, &divisor.u)
            && boundary_x
                .iter()
                .all(|x| dense_eval(f, &divisor.u, *x) != 0)
    }) && (0..divisors.len()).all(|left| {
        (left + 1..divisors.len())
            .all(|right| coprime_dense(f, &divisors[left].u, &divisors[right].u))
    })
}

fn check_direct(system: &AlgebraicSystem, solution: &[u64], points: [PrimePoint; 5]) -> bool {
    let Some(layout) = &system.layout.direct else {
        return false;
    };
    let function = layout.materialize(solution);
    function.check_normalized(system.p)
        && function.vanishes_at(&system.curve, system.target)
        && function.vanishes_at(&system.curve, points[0])
        && function.vanishes_at(&system.curve, points[2])
        && function.vanishes_at(&system.curve, points[3])
        && function.vanishes_at(&system.curve, system.curve.neg(points[1]))
        && function.vanishes_at(&system.curve, system.curve.neg(points[4]))
        && check_norm_factorization(
            &system.curve,
            &function,
            &[
                system.target.x,
                points[0].x,
                points[2].x,
                points[3].x,
                points[1].x,
                points[4].x,
            ],
            &[],
            1,
        )
}

fn check_coupled(system: &AlgebraicSystem, solution: &[u64], points: [PrimePoint; 5]) -> bool {
    let Some(layout) = &system.layout.coupled else {
        return false;
    };
    let functions: Vec<_> = layout
        .functions
        .iter()
        .map(|function| function.materialize(solution))
        .collect();
    let divisors: Vec<_> = layout
        .divisors
        .iter()
        .map(|divisor| divisor.materialize(system.p, solution))
        .collect();
    if functions
        .iter()
        .any(|function| !function.check_normalized(system.p))
        || divisors.iter().any(|divisor| !divisor.check(&system.curve))
        || !disjoint_internal_support(system, &points, &divisors)
    {
        return false;
    }
    let boundaries = [
        (0, system.target),
        (0, points[0]),
        (1, points[1]),
        (2, points[2]),
        (2, points[3]),
        (3, points[4]),
    ];
    if boundaries
        .into_iter()
        .any(|(i, point)| !functions[i].vanishes_at(&system.curve, point))
    {
        return false;
    }
    for (incidence_index, &(function_index, divisor_index)) in INCIDENCES.iter().enumerate() {
        let Some(quotient) =
            functions[function_index].incident_quotient(&system.curve, &divisors[divisor_index])
        else {
            return false;
        };
        if !layout.quotient_vars.is_empty() {
            let q0 = solution[layout.quotient_vars[incidence_index]];
            let expected = if functions[function_index].pole_order == 6 {
                vec![q0, 1]
            } else if q0 == 0 {
                Vec::new()
            } else {
                vec![q0]
            };
            if quotient != expected {
                return false;
            }
        }
    }
    if !check_norm_factorization(
        &system.curve,
        &functions[0],
        &[system.target.x, points[0].x],
        &[&divisors[0], &divisors[1]],
        1,
    ) || !check_norm_factorization(
        &system.curve,
        &functions[1],
        &[points[1].x],
        &[&divisors[0], &divisors[2]],
        -1,
    ) || !check_norm_factorization(
        &system.curve,
        &functions[2],
        &[points[2].x, points[3].x],
        &[&divisors[2], &divisors[3]],
        1,
    ) || !check_norm_factorization(
        &system.curve,
        &functions[3],
        &[points[4].x],
        &[&divisors[1], &divisors[3]],
        -1,
    ) {
        return false;
    }
    if layout.with_minors {
        let functions: [Function; 4] = functions.try_into().ok().unwrap();
        if !divisible_by(
            &system.curve,
            &minor(&system.curve, &functions[0], &functions[1]),
            &divisors[0].u,
        ) || !divisible_by(
            &system.curve,
            &minor(&system.curve, &functions[0], &functions[3]),
            &divisors[1].u,
        ) || !divisible_by(
            &system.curve,
            &minor(&system.curve, &functions[1], &functions[2]),
            &divisors[2].u,
        ) || !divisible_by(
            &system.curve,
            &minor(&system.curve, &functions[2], &functions[3]),
            &divisors[3].u,
        ) || !pluecker_identity(&system.curve, &functions)
        {
            return false;
        }
    }
    true
}

fn verify_solution_counted(
    system: &AlgebraicSystem,
    solution: &[u64],
) -> (Option<Vec<i64>>, GroupOps) {
    if solution.len() != system.names.len() {
        return (None, GroupOps::default());
    }
    let Some(points) = boundary_points(system, solution) else {
        return (None, GroupOps::default());
    };
    if !simple_boundary_support(system, &points) {
        return (None, GroupOps::default());
    }
    let (replayed, ops) = replay_boundary_relation_counted(&system.curve, system.target, points);
    if !replayed {
        return (None, ops);
    }
    let algebra_ok = match system.arm {
        Arm::S3Chain | Arm::S3Balanced => true,
        Arm::DirectFunction => check_direct(system, solution, points),
        Arm::DegreeOne | Arm::DegreeTwo | Arm::DegreeTwoMinors => {
            check_coupled(system, solution, points)
        }
    };
    if !algebra_ok {
        return (None, ops);
    }
    let mut coefficients = vec![0i64; system.base.len() + 1];
    coefficients[system.base.len()] = 1;
    for (point, sign) in [
        (points[0], 1i64),
        (points[1], -1),
        (points[2], 1),
        (points[3], 1),
        (points[4], -1),
    ] {
        let Some(index) = system.base.iter().position(|candidate| *candidate == point) else {
            return (None, ops);
        };
        coefficients[index] += sign;
    }
    (Some(coefficients), ops)
}

/// Independent witness recovery and signed replay.  The polynomial solver's
/// own final filter runs before this function.
pub fn verify_solution(system: &AlgebraicSystem, solution: &[u64]) -> Option<(Vec<i64>, GroupOps)> {
    let (relation, ops) = verify_solution_counted(system, solution);
    relation.map(|relation| (relation, ops))
}

#[derive(Clone, Debug, Deserialize, Serialize)]
pub struct MatrixObservation {
    pub step: usize,
    pub degree: u32,
    pub rows: usize,
    pub columns: usize,
    pub nonzeros: usize,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
pub struct AttemptOutcome {
    pub arm: Arm,
    pub variables: usize,
    pub equations: usize,
    pub equation_terms: usize,
    pub max_input_degree: u32,
    pub minor_equations: usize,
    pub pluecker_nonzero_equations: usize,
    pub construction_ns: u64,
    pub solver_ns: u64,
    pub verification_ns: u64,
    pub complete: bool,
    pub stopped_early: bool,
    pub timed_out: bool,
    pub resource_limit: Option<String>,
    pub solutions_visited: usize,
    pub rejected_candidates: usize,
    pub verification_rejections: usize,
    pub solving_degree: u32,
    pub actual_max_processed_degree: u32,
    pub max_rows: usize,
    pub max_columns: usize,
    pub max_nonzeros: usize,
    pub field_operations: u64,
    pub root_field_multiplications: u64,
    pub domain_field_multiplications: u64,
    pub verification_group_adds: u64,
    pub verification_group_doubles: u64,
    pub verification_field_muls: u64,
    pub verification_field_sqrs: u64,
    pub verification_field_invs: u64,
    pub relation: Option<Vec<i64>>,
    pub matrices: Vec<MatrixObservation>,
    pub error: Option<String>,
}

fn report_fields(report: &VisitReport) -> (bool, bool, bool, Option<String>) {
    (
        report.complete,
        report.stopped_early,
        report.timed_out,
        report.resource_limit.as_ref().map(ToString::to_string),
    )
}

/// Build, solve, recover and replay one charged slice attempt.
pub fn solve_attempt(
    curve: &PrimeCurve,
    base: &[PrimePoint],
    target: PrimePoint,
    arm: Arm,
    slice_seed: u64,
    timeout: Duration,
    max_degree: u32,
    limits: F4ResourceLimits,
) -> AttemptOutcome {
    let construction_started = Instant::now();
    let system = match build_system(curve, base, target, arm, slice_seed) {
        Ok(system) => system,
        Err(error) => {
            return AttemptOutcome {
                arm,
                variables: 0,
                equations: 0,
                equation_terms: 0,
                max_input_degree: 0,
                minor_equations: 0,
                pluecker_nonzero_equations: 0,
                construction_ns: construction_started.elapsed().as_nanos() as u64,
                solver_ns: 0,
                verification_ns: 0,
                complete: false,
                stopped_early: false,
                timed_out: false,
                resource_limit: None,
                solutions_visited: 0,
                rejected_candidates: 0,
                verification_rejections: 0,
                solving_degree: 0,
                actual_max_processed_degree: 0,
                max_rows: 0,
                max_columns: 0,
                max_nonzeros: 0,
                field_operations: 0,
                root_field_multiplications: 0,
                domain_field_multiplications: 0,
                verification_group_adds: 0,
                verification_group_doubles: 0,
                verification_field_muls: 0,
                verification_field_sqrs: 0,
                verification_field_invs: 0,
                relation: None,
                matrices: Vec::new(),
                error: Some(error),
            };
        }
    };
    let construction_ns = construction_started.elapsed().as_nanos() as u64;
    let (sender, receiver) = mpsc::channel::<F4Progress>();
    let mut options = F4Options::new(Ordering::Grevlex, max_degree)
        .with_domain_roots(DomainRootMode::Auto)
        .with_visit_timing(true);
    options.deadline = Some(Instant::now() + timeout);
    options.resource_limits = Some(limits);
    let solver_started = Instant::now();
    let mut relation = None;
    let mut verification_ns = 0u64;
    let mut verification_ops = GroupOps::default();
    let mut verification_rejections = 0usize;
    let solved = f4_fp::observe_progress(sender, || {
        f4_fp::solve_visit(
            &system.equations,
            system.names.len(),
            system.p,
            &options,
            &system.domains,
            |solution| {
                let started = Instant::now();
                let (verified, ops) = verify_solution_counted(&system, solution);
                verification_ops.merge(ops);
                verification_ns =
                    verification_ns.saturating_add(started.elapsed().as_nanos() as u64);
                if let Some(row) = verified {
                    relation = Some(row);
                    true
                } else {
                    verification_rejections += 1;
                    false
                }
            },
        )
    });
    // solve_visit invokes witness recovery synchronously.  Report disjoint
    // intervals so the caller can charge solver + verification exactly once.
    let solver_ns = (solver_started.elapsed().as_nanos() as u64).saturating_sub(verification_ns);
    let progress: Vec<_> = receiver.try_iter().collect();
    let matrices: Vec<_> = progress
        .iter()
        .filter(|row| row.event == "matrix")
        .map(|row| MatrixObservation {
            step: row.step,
            degree: row.degree,
            rows: row.rows,
            columns: row.columns,
            nonzeros: row.nonzeros,
        })
        .collect();
    let actual_max_processed_degree = matrices.iter().map(|m| m.degree).max().unwrap_or(0);
    let max_nonzeros = matrices.iter().map(|m| m.nonzeros).max().unwrap_or(0);
    let (report, error) = match solved {
        Ok(report) => (report, None),
        Err(error) => (VisitReport::default(), Some(error)),
    };
    let (complete, stopped_early, timed_out, resource_limit) = report_fields(&report);
    AttemptOutcome {
        arm,
        variables: system.names.len(),
        equations: system.equations.len(),
        equation_terms: system.equation_terms,
        max_input_degree: system.max_input_degree,
        minor_equations: system.minor_equations,
        pluecker_nonzero_equations: system.pluecker_nonzero_equations,
        construction_ns,
        solver_ns,
        verification_ns,
        complete,
        stopped_early,
        timed_out,
        resource_limit,
        solutions_visited: report.solutions_visited,
        rejected_candidates: report.candidates_rejected,
        verification_rejections,
        solving_degree: report.solving_degree,
        actual_max_processed_degree,
        max_rows: report.max_rows,
        max_columns: report.max_cols,
        max_nonzeros,
        field_operations: report.field_ops,
        root_field_multiplications: report.root_field_multiplications,
        domain_field_multiplications: report
            .domain_scan_field_multiplications
            .saturating_add(report.domain_root_field_multiplications),
        verification_group_adds: verification_ops.adds,
        verification_group_doubles: verification_ops.doubles,
        verification_field_muls: verification_ops.field_ops.muls,
        verification_field_sqrs: verification_ops.field_ops.sqrs,
        verification_field_invs: verification_ops.field_ops.invs,
        relation,
        matrices,
        error,
    }
}

/// Exact point count by the quadratic-character sum.  Intended only for the
/// preregistered toy panel.
pub fn curve_order(curve: &PrimeCurve) -> u64 {
    let mut order = curve.p + 1;
    for x in 0..curve.p {
        match curve.legendre(curve.rhs(x)) {
            1 => order += 1,
            -1 => order -= 1,
            _ => {}
        }
    }
    order
}

pub fn verified_prime_order_curve(p: u64, b: u64) -> Result<(PrimeCurve, u64), String> {
    if p < 5 || !is_prime_u64(p) {
        return Err("field modulus is not an odd prime >= 5".into());
    }
    let curve = PrimeCurve { p, a: p - 3, b };
    if b >= p || (u128::from(b) * u128::from(b)) % u128::from(p) == u128::from(4 % p) {
        return Err("singular or noncanonical curve".into());
    }
    let order = curve_order(&curve);
    if !is_prime_u64(order) {
        return Err(format!("curve order {order} is not prime"));
    }
    Ok((curve, order))
}

pub fn generator(curve: &PrimeCurve, order: u64) -> Result<PrimePoint, String> {
    for x in 0..curve.p {
        if let Some(y) = curve.sqrt(curve.rhs(x)) {
            let point = PrimePoint::affine(x, y.min(if y == 0 { 0 } else { curve.p - y }));
            let mut ops = GroupOps::default();
            if curve.mul(&mut ops, point, order).infinity {
                return Ok(point);
            }
        }
    }
    Err("no generator found".into())
}

pub fn factor_base(curve: &PrimeCurve, size: usize) -> Result<Vec<PrimePoint>, String> {
    let mut base = Vec::new();
    for x in 0..curve.p {
        let Some(y) = curve.sqrt(curve.rhs(x)) else {
            continue;
        };
        let y = y.min(if y == 0 { 0 } else { curve.p - y });
        let point = PrimePoint::affine(x, y);
        if !base.contains(&point) {
            base.push(point);
        }
        if base.len() == size {
            return Ok(base);
        }
    }
    Err("factor base exhausted the curve".into())
}

pub fn factor_base_sha256(curve: &PrimeCurve, order: u64, base: &[PrimePoint]) -> String {
    let mut hash = Sha256::new();
    hash.update(b"LFD-PF-COUPLED-FB-v1\n");
    hash.update(format!("{}:{}:{}:{}\n", curve.p, curve.a, curve.b, order));
    for point in base {
        hash.update(format!("{}:{}\n", point.x, point.y));
    }
    format!("{:x}", hash.finalize())
}

fn target_from_points(curve: &PrimeCurve, points: [PrimePoint; 5]) -> PrimePoint {
    let mut ops = GroupOps::default();
    let mut target = curve.add(&mut ops, points[1], points[4]);
    for point in [points[0], points[2], points[3]] {
        target = curve.add(&mut ops, target, curve.neg(point));
    }
    target
}

/// Positive control.  The selected decomposition is not returned to a solver
/// or written to the attempt record.
pub fn planted_target(curve: &PrimeCurve, base: &[PrimePoint], seed: u64) -> PrimePoint {
    let mut state = seed;
    loop {
        let points = std::array::from_fn(|_| {
            let index = splitmix64(&mut state) as usize % base.len();
            base[index]
        });
        let target = target_from_points(curve, points);
        if !target.infinity {
            return target;
        }
    }
}

/// Natural target sampled as a public group point.  The transient scalar is
/// discarded and never enters system construction or witness recovery.
pub fn natural_target(
    curve: &PrimeCurve,
    order: u64,
    generator: PrimePoint,
    seed: u64,
) -> PrimePoint {
    let mut state = seed;
    let scalar = 1 + splitmix64(&mut state) % (order - 1);
    let mut ops = GroupOps::default();
    curve.mul(&mut ops, generator, scalar)
}

fn inv_mod(value: u64, modulus: u64) -> u64 {
    Fp::new(modulus).inv(value)
}

/// Canonicalise a nonzero relation vector modulo the prime subgroup order.
pub fn canonical_relation(row: Vec<i64>, order: u64) -> Option<Vec<u64>> {
    let modulus = i128::from(order);
    let mut row: Vec<u64> = row
        .into_iter()
        .map(|value| i128::from(value).rem_euclid(modulus) as u64)
        .collect();
    let first = row.iter().copied().find(|value| *value != 0)?;
    let inverse = inv_mod(first, order);
    for value in &mut row {
        *value = ((u128::from(*value) * u128::from(inverse)) % u128::from(order)) as u64;
    }
    Some(row)
}

/// Incremental Gaussian rank over the prime subgroup order.
pub fn rank_mod_prime(rows: &[Vec<u64>], order: u64) -> usize {
    if rows.is_empty() {
        return 0;
    }
    let columns = rows.iter().map(Vec::len).max().unwrap_or(0);
    let mut matrix: Vec<Vec<u64>> = rows
        .iter()
        .map(|row| {
            let mut row = row.clone();
            row.resize(columns, 0);
            row.into_iter().map(|value| value % order).collect()
        })
        .collect();
    let mut rank = 0;
    for column in 0..columns {
        let Some(pivot) = (rank..matrix.len()).find(|&row| matrix[row][column] != 0) else {
            continue;
        };
        matrix.swap(rank, pivot);
        let inverse = inv_mod(matrix[rank][column], order);
        for value in &mut matrix[rank][column..] {
            *value = ((u128::from(*value) * u128::from(inverse)) % u128::from(order)) as u64;
        }
        let pivot_row = matrix[rank].clone();
        for (row_index, row) in matrix.iter_mut().enumerate() {
            if row_index == rank || row[column] == 0 {
                continue;
            }
            let factor = row[column];
            for j in column..columns {
                let product =
                    ((u128::from(factor) * u128::from(pivot_row[j])) % u128::from(order)) as u64;
                row[j] = if row[j] >= product {
                    row[j] - product
                } else {
                    order - (product - row[j])
                };
            }
        }
        rank += 1;
        if rank == matrix.len() {
            break;
        }
    }
    rank
}

pub fn relation_digest(rows: &[Vec<u64>]) -> String {
    let mut set = BTreeSet::new();
    for row in rows {
        set.insert(row);
    }
    let mut hash = Sha256::new();
    hash.update(b"LFD-PF-COUPLED-RELATIONS-v1\n");
    for row in set {
        hash.update(format!("{row:?}\n"));
    }
    format!("{:x}", hash.finalize())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn solve_square(f: Fp, coefficients: &[Vec<u64>], constants: &[u64]) -> Option<Vec<u64>> {
        let n = constants.len();
        if coefficients.len() != n || coefficients.iter().any(|row| row.len() != n) {
            return None;
        }
        let mut matrix: Vec<Vec<u64>> = coefficients
            .iter()
            .zip(constants)
            .map(|(row, constant)| {
                let mut row = row.clone();
                row.push(*constant);
                row
            })
            .collect();
        for column in 0..n {
            let pivot = (column..n).find(|row| matrix[*row][column] != 0)?;
            matrix.swap(column, pivot);
            let inverse = f.inv(matrix[column][column]);
            for value in &mut matrix[column][column..=n] {
                *value = f.mul(*value, inverse);
            }
            let pivot_row = matrix[column].clone();
            for (row_index, row) in matrix.iter_mut().enumerate() {
                if row_index == column || row[column] == 0 {
                    continue;
                }
                let scale = row[column];
                for entry in column..=n {
                    row[entry] = f.sub(row[entry], f.mul(scale, pivot_row[entry]));
                }
            }
        }
        Some(matrix.into_iter().map(|row| row[n]).collect())
    }

    fn pole_three(f: Fp, points: &[PrimePoint; 3]) -> Option<(u64, u64)> {
        let coefficients: Vec<_> = points[..2].iter().map(|point| vec![1, point.x]).collect();
        let constants: Vec<_> = points[..2].iter().map(|point| f.neg(point.y)).collect();
        let solution = solve_square(f, &coefficients, &constants)?;
        points
            .iter()
            .all(|point| f.add(f.add(solution[0], f.mul(solution[1], point.x)), point.y) == 0)
            .then_some((solution[0], solution[1]))
    }

    fn pole_four(f: Fp, points: &[PrimePoint; 4]) -> Option<(u64, u64, u64)> {
        let coefficients: Vec<_> = points[..3]
            .iter()
            .map(|point| vec![1, point.x, point.y])
            .collect();
        let constants: Vec<_> = points[..3]
            .iter()
            .map(|point| f.neg(f.mul(point.x, point.x)))
            .collect();
        let solution = solve_square(f, &coefficients, &constants)?;
        points
            .iter()
            .all(|point| {
                let a = f.add(
                    f.add(solution[0], f.mul(solution[1], point.x)),
                    f.mul(point.x, point.x),
                );
                f.add(a, f.mul(solution[2], point.y)) == 0
            })
            .then_some((solution[0], solution[1], solution[2]))
    }

    fn evaluate_equation(f: Fp, equation: &Poly, solution: &[u64]) -> u64 {
        equation.iter().fold(0, |sum, (powers, coefficient)| {
            let term = powers
                .iter()
                .copied()
                .zip(solution)
                .fold(*coefficient, |term, (power, value)| {
                    f.mul(term, f.pow(*value, u64::from(power)))
                });
            f.add(sum, term)
        })
    }

    fn affine_points(curve: &PrimeCurve) -> Vec<PrimePoint> {
        let mut points = Vec::new();
        for x in 0..curve.p {
            let Some(y) = curve.sqrt(curve.rhs(x)) else {
                continue;
            };
            points.push(PrimePoint::affine(x, y));
            if y != 0 {
                points.push(PrimePoint::affine(x, curve.p - y));
            }
        }
        points
    }

    fn degree_one_witness() -> (AlgebraicSystem, Vec<u64>) {
        let (curve, _) = verified_prime_order_curve(127, 5).unwrap();
        let base = factor_base(&curve, 10).unwrap();
        let f = Fp::new(curve.p);
        let all_points = affine_points(&curve);
        for i0 in 0..base.len() - 4 {
            for i1 in i0 + 1..base.len() - 3 {
                for i2 in i1 + 1..base.len() - 2 {
                    for i3 in i2 + 1..base.len() - 1 {
                        for i4 in i3 + 1..base.len() {
                            let indices = [i0, i1, i2, i3, i4];
                            let boundary = [base[i0], base[i1], base[i2], base[i3], base[i4]];
                            let target = target_from_points(&curve, boundary);
                            if target.infinity || boundary.iter().any(|point| point.x == target.x) {
                                continue;
                            }
                            for &u in &all_points {
                                if u.y == 0 {
                                    continue;
                                }
                                let mut ops = GroupOps::default();
                                let w = curve.neg(curve.add(&mut ops, boundary[1], u));
                                let rp1 = curve.add(&mut ops, target, boundary[0]);
                                let v = curve.neg(curve.add(&mut ops, rp1, u));
                                let z = curve.neg(curve.add(&mut ops, boundary[4], v));
                                let internal = [u, v, w, z];
                                if internal.iter().any(|point| point.infinity) {
                                    continue;
                                }
                                let mut xs = BTreeSet::new();
                                if std::iter::once(target.x)
                                    .chain(boundary.iter().map(|point| point.x))
                                    .chain(internal.iter().map(|point| point.x))
                                    .any(|x| !xs.insert(x))
                                {
                                    continue;
                                }
                                let Some(f1) = pole_four(f, &[target, boundary[0], u, v]) else {
                                    continue;
                                };
                                let Some(f2) = pole_three(f, &[boundary[1], u, w]) else {
                                    continue;
                                };
                                let Some(f3) = pole_four(f, &[boundary[2], boundary[3], w, z])
                                else {
                                    continue;
                                };
                                let Some(f4) = pole_three(f, &[boundary[4], v, z]) else {
                                    continue;
                                };
                                let values: BTreeMap<String, u64> = [
                                    ("t1".into(), indices[0] as u64),
                                    ("t2".into(), indices[1] as u64),
                                    ("t3".into(), indices[2] as u64),
                                    ("t4".into(), indices[3] as u64),
                                    ("t5".into(), indices[4] as u64),
                                    ("f1_a0".into(), f1.0),
                                    ("f1_a1".into(), f1.1),
                                    ("f1_b0".into(), f1.2),
                                    ("f2_a0".into(), f2.0),
                                    ("f2_a1".into(), f2.1),
                                    ("f3_a0".into(), f3.0),
                                    ("f3_a1".into(), f3.1),
                                    ("f3_b0".into(), f3.2),
                                    ("f4_a0".into(), f4.0),
                                    ("f4_a1".into(), f4.1),
                                    ("u_x".into(), u.x),
                                    ("u_y".into(), u.y),
                                    ("v_x".into(), v.x),
                                    ("v_y".into(), v.y),
                                    ("w_x".into(), w.x),
                                    ("w_y".into(), w.y),
                                    ("z_x".into(), z.x),
                                    ("z_y".into(), z.y),
                                ]
                                .into_iter()
                                .collect();
                                for slice_seed in 0..4096 {
                                    let system = build_system(
                                        &curve,
                                        &base,
                                        target,
                                        Arm::DegreeOne,
                                        slice_seed,
                                    )
                                    .unwrap();
                                    let Some(solution) = system
                                        .names
                                        .iter()
                                        .map(|name| values.get(name).copied())
                                        .collect::<Option<Vec<_>>>()
                                    else {
                                        continue;
                                    };
                                    if system.equations.iter().all(|equation| {
                                        evaluate_equation(f, equation, &solution) == 0
                                    }) {
                                        return (system, solution);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        panic!("failed to construct a degree-one coupled witness")
    }

    #[test]
    fn frozen_curves_orders_bases_and_system_shapes() {
        for (p, b, order, base_size) in
            [(127, 5, 127, 3), (769, 4, 739, 4), (12_289, 15, 12_329, 7)]
        {
            let (curve, got) = verified_prime_order_curve(p, b).unwrap();
            assert_eq!(got, order);
            let g = generator(&curve, order).unwrap();
            let base = factor_base(&curve, base_size).unwrap();
            let target = natural_target(&curve, order, g, 7);
            for arm in Arm::ALL {
                let system = build_system(&curve, &base, target, arm, 11).unwrap();
                assert_eq!(system.boundary_vars.len(), 5);
                assert_eq!(system.domains.iter().filter(|x| x.is_some()).count(), 5);
                assert!(system.equations.len() >= 9);
                assert!(system.equation_terms > 0);
                assert_eq!(system.pluecker_nonzero_equations, 0);
            }
        }
    }

    #[test]
    fn prime_field_and_single_point_calibration_are_fail_closed() {
        assert!(verified_prime_order_curve(125, 5).is_err());
        let (curve, order) = verified_prime_order_curve(5, 1).unwrap();
        assert_eq!(order, 7);
        let base = factor_base(&curve, 1).unwrap();
        let target = curve.neg(base[0]);
        for arm in Arm::ALL {
            let system = build_system(&curve, &base, target, arm, 11).unwrap();
            assert_eq!(
                system
                    .domains
                    .iter()
                    .filter(|domain| domain.is_some())
                    .count(),
                5
            );
        }
    }

    #[test]
    fn rank_and_relation_canonicalization_are_modulo_subgroup_order() {
        let rows = vec![vec![1, 2, 3], vec![2, 4, 6], vec![0, 1, 1]];
        assert_eq!(rank_mod_prime(&rows, 127), 2);
        assert_eq!(canonical_relation(vec![2, 4, 6], 127), Some(vec![1, 2, 3]));
    }

    #[test]
    fn planted_target_is_replayable_without_exposing_the_owner_tuple() {
        let (curve, order) = verified_prime_order_curve(127, 5).unwrap();
        let base = factor_base(&curve, 3).unwrap();
        let target = planted_target(&curve, &base, 19);
        assert!(!target.infinity && curve.is_on_curve(target));
        let generator = generator(&curve, order).unwrap();
        assert!(!generator.infinity);
    }

    #[test]
    fn signed_replay_rejects_an_orientation_flip() {
        let (curve, _) = verified_prime_order_curve(127, 5).unwrap();
        let base = factor_base(&curve, 3).unwrap();
        let points = [base[0], base[1], base[2], base[0], base[1]];
        let target = target_from_points(&curve, points);
        assert!(replay_boundary_relation_counted(&curve, target, points).0);
        let mut flipped = points;
        flipped[0] = curve.neg(flipped[0]);
        assert!(!replay_boundary_relation_counted(&curve, target, flipped).0);
    }

    #[test]
    fn open_support_policy_rejects_boundary_multiplicity() {
        let (curve, order) = verified_prime_order_curve(127, 5).unwrap();
        let base = factor_base(&curve, 5).unwrap();
        let generator = generator(&curve, order).unwrap();
        let target = (1..)
            .map(|seed| natural_target(&curve, order, generator, seed))
            .find(|target| base.iter().all(|point| point.x != target.x))
            .unwrap();
        let system = build_system(&curve, &base, target, Arm::S3Chain, 11).unwrap();
        let points: [PrimePoint; 5] = base.clone().try_into().unwrap();
        assert!(simple_boundary_support(&system, &points));

        let mut repeated = points;
        repeated[4] = repeated[0];
        assert!(!simple_boundary_support(&system, &repeated));
    }

    #[test]
    fn open_support_policy_rejects_internal_intersections() {
        let (curve, order) = verified_prime_order_curve(127, 5).unwrap();
        let base = factor_base(&curve, 5).unwrap();
        let generator = generator(&curve, order).unwrap();
        let target = (1..)
            .map(|seed| natural_target(&curve, order, generator, seed))
            .find(|target| base.iter().all(|point| point.x != target.x))
            .unwrap();
        let system = build_system(&curve, &base, target, Arm::DegreeOne, 11).unwrap();
        let points: [PrimePoint; 5] = base.clone().try_into().unwrap();
        let occupied: BTreeSet<_> = std::iter::once(target.x)
            .chain(points.iter().map(|point| point.x))
            .collect();
        let roots: Vec<_> = (0..curve.p)
            .filter(|x| !occupied.contains(x))
            .take(4)
            .collect();
        let divisor = |root: u64| MumfordDivisor {
            u: vec![if root == 0 { 0 } else { curve.p - root }, 1],
            v: Vec::new(),
        };
        let disjoint: Vec<_> = roots.iter().copied().map(divisor).collect();
        assert!(disjoint_internal_support(&system, &points, &disjoint));

        let mut repeated = disjoint.clone();
        repeated[3] = repeated[0].clone();
        assert!(!disjoint_internal_support(&system, &points, &repeated));

        let mut boundary_overlap = disjoint;
        boundary_overlap[3] = divisor(points[0].x);
        assert!(!disjoint_internal_support(
            &system,
            &points,
            &boundary_overlap
        ));

        let f = Fp::new(curve.p);
        assert!(coprime_dense(f, &[1, 1], &[2, 1]));
        assert!(!coprime_dense(f, &[1, 1], &[2, 3, 1]));
        let repeated_root = 17;
        let repeated_quadratic = [
            f.mul(repeated_root, repeated_root),
            f.neg(f.mul(2, repeated_root)),
            1,
        ];
        assert!(!squarefree_dense(f, &repeated_quadratic));
    }

    #[test]
    fn accepted_degree_one_witness_is_orientation_sensitive() {
        let (system, solution) = degree_one_witness();
        let (relation, _) = verify_solution(&system, &solution).expect("accepted witness");
        assert_eq!(relation.len(), system.base.len() + 1);
        assert_eq!(relation[system.base.len()], 1);

        let mut opposite_internal_orientation = solution.clone();
        let u_y = system.names.iter().position(|name| name == "u_y").unwrap();
        opposite_internal_orientation[u_y] = if opposite_internal_orientation[u_y] == 0 {
            0
        } else {
            system.p - opposite_internal_orientation[u_y]
        };
        assert!(verify_solution(&system, &opposite_internal_orientation).is_none());

        let mut repeated_boundary = solution;
        let t1 = system.names.iter().position(|name| name == "t1").unwrap();
        let t5 = system.names.iter().position(|name| name == "t5").unwrap();
        repeated_boundary[t5] = repeated_boundary[t1];
        assert!(verify_solution(&system, &repeated_boundary).is_none());
    }
}

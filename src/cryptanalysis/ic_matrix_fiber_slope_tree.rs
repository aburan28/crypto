//! Solver-free qualification of quadratic `w` fibres and affine slope trees.
//!
//! This module is intentionally restricted to the public `F_1019` fixture used
//! by [`super::ic_coordinate_degree`].  It evaluates exact finite-field
//! identities and polynomial-system structure; it never invokes F4.

use std::collections::{BTreeMap, BTreeSet};

const P: u64 = 1019;
const A: u64 = 5;
const B: u64 = 1;
const SUBGROUP_ORDER: u64 = 251;
const COFACTOR: u64 = 4;

fn add_mod(left: u64, right: u64) -> u64 {
    ((left as u128 + right as u128) % P as u128) as u64
}

fn sub_mod(left: u64, right: u64) -> u64 {
    add_mod(left, P - right % P)
}

fn mul_mod(left: u64, right: u64) -> u64 {
    ((left as u128 * right as u128) % P as u128) as u64
}

fn pow_mod(mut base: u64, mut exponent: u64) -> u64 {
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = mul_mod(result, base);
        }
        base = mul_mod(base, base);
        exponent >>= 1;
    }
    result
}

fn inv_mod(value: u64) -> u64 {
    assert_ne!(value, 0);
    pow_mod(value, P - 2)
}

fn neg_mod(value: u64) -> u64 {
    sub_mod(0, value)
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

fn rhs(x: u64) -> u64 {
    add_mod(
        add_mod(mul_mod(mul_mod(x, x), x), mul_mod(A, mul_mod(x, x))),
        x,
    )
}

fn on_curve(point: Point) -> bool {
    match point {
        Point::Infinity => true,
        Point::Affine { x, y } => mul_mod(y, y) == rhs(x),
    }
}

fn add_points(left: Point, right: Point) -> Point {
    match (left, right) {
        (Point::Infinity, point) | (point, Point::Infinity) => point,
        (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
            if x1 == x2 && add_mod(y1, y2) == 0 {
                return Point::Infinity;
            }
            let slope = if x1 == x2 {
                let numerator =
                    add_mod(add_mod(mul_mod(3, mul_mod(x1, x1)), mul_mod(2 * A, x1)), B);
                let denominator = mul_mod(2, y1);
                if denominator == 0 {
                    return Point::Infinity;
                }
                mul_mod(numerator, inv_mod(denominator))
            } else {
                mul_mod(sub_mod(y2, y1), inv_mod(sub_mod(x2, x1)))
            };
            let x3 = sub_mod(sub_mod(sub_mod(mul_mod(slope, slope), A), x1), x2);
            let result = Point::Affine {
                x: x3,
                y: sub_mod(mul_mod(slope, sub_mod(x1, x3)), y1),
            };
            debug_assert!(on_curve(result));
            result
        }
    }
}

fn scalar_mul(mut scalar: u64, point: Point) -> Point {
    let mut result = Point::Infinity;
    let mut addend = point;
    while scalar != 0 {
        if scalar & 1 == 1 {
            result = add_points(result, addend);
        }
        addend = add_points(addend, addend);
        scalar >>= 1;
    }
    result
}

fn negate(point: Point) -> Point {
    match point {
        Point::Infinity => Point::Infinity,
        Point::Affine { x, y } => Point::Affine { x, y: neg_mod(y) },
    }
}

fn affine(point: Point) -> (u64, u64) {
    match point {
        Point::Affine { x, y } => (x, y),
        Point::Infinity => panic!("unexpected point at infinity"),
    }
}

fn generator() -> Point {
    for x in 0..P {
        for y in 0..P {
            if mul_mod(y, y) != rhs(x) {
                continue;
            }
            let candidate = scalar_mul(COFACTOR, Point::Affine { x, y });
            if candidate != Point::Infinity
                && scalar_mul(SUBGROUP_ORDER, candidate) == Point::Infinity
            {
                return candidate;
            }
        }
    }
    panic!("fixture generator missing")
}

fn generic_add(left: Point, right: Point) -> Option<(Point, u64)> {
    let (x1, y1) = affine(left);
    let (x2, y2) = affine(right);
    if x1 == x2 {
        return None;
    }
    let slope = mul_mod(sub_mod(y2, y1), inv_mod(sub_mod(x2, x1)));
    let sum = add_points(left, right);
    (sum != Point::Infinity).then_some((sum, slope))
}

fn w_from_x(x: u64) -> u64 {
    add_mod(x, inv_mod(x))
}

fn f3_scalar(x1: u64, x2: u64, x3: u64, a: u64, b: u64) -> u64 {
    let pairs = add_mod(add_mod(mul_mod(x1, x2), mul_mod(x1, x3)), mul_mod(x2, x3));
    let first = pow_mod(sub_mod(pairs, b), 2);
    let sum = add_mod(add_mod(add_mod(x1, x2), x3), a);
    sub_mod(
        first,
        mul_mod(4, mul_mod(mul_mod(mul_mod(x1, x2), x3), sum)),
    )
}

fn quotient_h3(w1: u64, w2: u64, w3: u64) -> u64 {
    let destination_a = neg_mod(mul_mod(2, A));
    let destination_b = sub_mod(mul_mod(A, A), 4 * B);
    f3_scalar(
        add_mod(w1, A),
        add_mod(w2, A),
        add_mod(w3, A),
        destination_a,
        destination_b,
    )
}

#[derive(Clone, Copy)]
struct Matrix8([[u64; 8]; 8]);

impl Matrix8 {
    fn zero() -> Self {
        Self([[0; 8]; 8])
    }

    fn identity() -> Self {
        let mut result = Self::zero();
        for index in 0..8 {
            result.0[index][index] = 1;
        }
        result
    }

    fn add(self, other: Self) -> Self {
        let mut result = Self::zero();
        for row in 0..8 {
            for column in 0..8 {
                result.0[row][column] = add_mod(self.0[row][column], other.0[row][column]);
            }
        }
        result
    }

    fn sub(self, other: Self) -> Self {
        let mut result = Self::zero();
        for row in 0..8 {
            for column in 0..8 {
                result.0[row][column] = sub_mod(self.0[row][column], other.0[row][column]);
            }
        }
        result
    }

    fn scale(self, scalar: u64) -> Self {
        let mut result = Self::zero();
        for row in 0..8 {
            for column in 0..8 {
                result.0[row][column] = mul_mod(self.0[row][column], scalar);
            }
        }
        result
    }

    fn mul(self, other: Self) -> Self {
        let mut result = Self::zero();
        for row in 0..8 {
            for middle in 0..8 {
                for column in 0..8 {
                    result.0[row][column] = add_mod(
                        result.0[row][column],
                        mul_mod(self.0[row][middle], other.0[middle][column]),
                    );
                }
            }
        }
        result
    }

    fn determinant(self) -> u64 {
        let mut matrix = self.0;
        let mut determinant = 1;
        for column in 0..8 {
            let Some(pivot) = (column..8).find(|row| matrix[*row][column] != 0) else {
                return 0;
            };
            if pivot != column {
                matrix.swap(pivot, column);
                determinant = neg_mod(determinant);
            }
            let pivot_value = matrix[column][column];
            determinant = mul_mod(determinant, pivot_value);
            let inverse = inv_mod(pivot_value);
            for row in column + 1..8 {
                let factor = mul_mod(matrix[row][column], inverse);
                for entry in column..8 {
                    matrix[row][entry] =
                        sub_mod(matrix[row][entry], mul_mod(factor, matrix[column][entry]));
                }
            }
        }
        determinant
    }
}

fn fibre_operator(w: u64, axis: usize) -> Matrix8 {
    let matrix = [[0, neg_mod(1)], [1, w]];
    let mut result = Matrix8::zero();
    for column in 0..8 {
        let bits = [(column >> 2) & 1, (column >> 1) & 1, column & 1];
        for output_bit in 0..2 {
            let coefficient = matrix[output_bit][bits[axis]];
            let mut output = bits;
            output[axis] = output_bit;
            let row = (output[0] << 2) | (output[1] << 1) | output[2];
            result.0[row][column] = coefficient;
        }
    }
    result
}

fn f3_operator(w1: u64, w2: u64, w3: u64) -> Matrix8 {
    let x1 = fibre_operator(w1, 0);
    let x2 = fibre_operator(w2, 1);
    let x3 = fibre_operator(w3, 2);
    let identity = Matrix8::identity();
    let pairs = x1.mul(x2).add(x1.mul(x3)).add(x2.mul(x3));
    let first = pairs.sub(identity.scale(B));
    first.mul(first).sub(
        x1.mul(x2)
            .mul(x3)
            .mul(x1.add(x2).add(x3).add(identity.scale(A)))
            .scale(4),
    )
}

fn direct_lift_product(xs: [u64; 3]) -> u64 {
    let lifts = [
        [xs[0], inv_mod(xs[0])],
        [xs[1], inv_mod(xs[1])],
        [xs[2], inv_mod(xs[2])],
    ];
    let mut product = 1;
    for left in lifts[0] {
        for right in lifts[1] {
            for target in lifts[2] {
                product = mul_mod(product, f3_scalar(left, right, target, A, B));
            }
        }
    }
    product
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct Polynomial {
    variables: usize,
    terms: BTreeMap<Vec<u8>, u64>,
}

impl Polynomial {
    fn zero(variables: usize) -> Self {
        Self {
            variables,
            terms: BTreeMap::new(),
        }
    }

    fn constant(variables: usize, value: u64) -> Self {
        let mut result = Self::zero(variables);
        result.add_term(vec![0; variables], value);
        result
    }

    fn variable(variables: usize, index: usize) -> Self {
        let mut exponents = vec![0; variables];
        exponents[index] = 1;
        let mut result = Self::zero(variables);
        result.add_term(exponents, 1);
        result
    }

    fn add_term(&mut self, exponents: Vec<u8>, coefficient: u64) {
        let coefficient = coefficient % P;
        if coefficient == 0 {
            return;
        }
        let updated = add_mod(
            self.terms.get(&exponents).copied().unwrap_or(0),
            coefficient,
        );
        if updated == 0 {
            self.terms.remove(&exponents);
        } else {
            self.terms.insert(exponents, updated);
        }
    }

    fn add(&self, other: &Self) -> Self {
        let mut result = self.clone();
        for (exponents, coefficient) in &other.terms {
            result.add_term(exponents.clone(), *coefficient);
        }
        result
    }

    fn sub(&self, other: &Self) -> Self {
        let mut result = self.clone();
        for (exponents, coefficient) in &other.terms {
            result.add_term(exponents.clone(), neg_mod(*coefficient));
        }
        result
    }

    fn scale(&self, scalar: u64) -> Self {
        let mut result = Self::zero(self.variables);
        for (exponents, coefficient) in &self.terms {
            result.add_term(exponents.clone(), mul_mod(*coefficient, scalar));
        }
        result
    }

    fn mul(&self, other: &Self) -> Self {
        let mut result = Self::zero(self.variables);
        for (left, left_coefficient) in &self.terms {
            for (right, right_coefficient) in &other.terms {
                let exponents = left
                    .iter()
                    .zip(right)
                    .map(|(l, r)| l.checked_add(*r).expect("polynomial exponent overflow"))
                    .collect();
                result.add_term(exponents, mul_mod(*left_coefficient, *right_coefficient));
            }
        }
        result
    }

    fn pow(&self, mut exponent: usize) -> Self {
        let mut result = Self::constant(self.variables, 1);
        let mut base = self.clone();
        while exponent != 0 {
            if exponent & 1 == 1 {
                result = result.mul(&base);
            }
            base = base.mul(&base);
            exponent >>= 1;
        }
        result
    }

    fn evaluate(&self, values: &[u64]) -> u64 {
        self.terms.iter().fold(0, |sum, (exponents, coefficient)| {
            let term =
                values
                    .iter()
                    .zip(exponents)
                    .fold(*coefficient, |product, (value, exponent)| {
                        mul_mod(product, pow_mod(*value, u64::from(*exponent)))
                    });
            add_mod(sum, term)
        })
    }

    fn degree(&self) -> u32 {
        self.terms
            .keys()
            .map(|exponents| exponents.iter().map(|value| u32::from(*value)).sum())
            .max()
            .unwrap_or(0)
    }

    fn scope(&self) -> BTreeSet<usize> {
        let mut result = BTreeSet::new();
        for exponents in self.terms.keys() {
            for (index, exponent) in exponents.iter().enumerate() {
                if *exponent != 0 {
                    result.insert(index);
                }
            }
        }
        result
    }
}

fn polynomial_f3(x1: &Polynomial, x2: &Polynomial, x3: &Polynomial, a: u64, b: u64) -> Polynomial {
    let pairs = x1.mul(x2).add(&x1.mul(x3)).add(&x2.mul(x3));
    pairs
        .sub(&Polynomial::constant(x1.variables, b))
        .pow(2)
        .sub(
            &x1.mul(x2)
                .mul(x3)
                .mul(
                    &x1.add(x2)
                        .add(x3)
                        .add(&Polynomial::constant(x1.variables, a)),
                )
                .scale(4),
        )
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SystemSummary {
    pub name: &'static str,
    pub variables: usize,
    pub equations: usize,
    pub nonzero_terms: usize,
    pub maximum_input_degree: u32,
    pub min_fill_width_upper_bound: usize,
    pub witness_valid: bool,
}

fn min_fill_width(variables: usize, equations: &[Polynomial]) -> usize {
    let mut graph = vec![BTreeSet::new(); variables];
    for equation in equations {
        let scope: Vec<_> = equation.scope().into_iter().collect();
        for (position, left) in scope.iter().enumerate() {
            for right in &scope[position + 1..] {
                graph[*left].insert(*right);
                graph[*right].insert(*left);
            }
        }
    }
    let mut active: BTreeSet<_> = (0..variables).collect();
    let mut width = 0;
    while !active.is_empty() {
        let selected = *active
            .iter()
            .min_by_key(|node| {
                let neighbours: Vec<_> = graph[**node].intersection(&active).copied().collect();
                let mut fill = 0;
                for (position, left) in neighbours.iter().enumerate() {
                    for right in &neighbours[position + 1..] {
                        if !graph[*left].contains(right) {
                            fill += 1;
                        }
                    }
                }
                (fill, neighbours.len(), **node)
            })
            .expect("active graph is nonempty");
        let neighbours: Vec<_> = graph[selected].intersection(&active).copied().collect();
        width = width.max(neighbours.len());
        for (position, left) in neighbours.iter().enumerate() {
            for right in &neighbours[position + 1..] {
                graph[*left].insert(*right);
                graph[*right].insert(*left);
            }
        }
        active.remove(&selected);
    }
    width
}

fn summarize(name: &'static str, equations: &[Polynomial], values: &[u64]) -> SystemSummary {
    SystemSummary {
        name,
        variables: values.len(),
        equations: equations.len(),
        nonzero_terms: equations.iter().map(|equation| equation.terms.len()).sum(),
        maximum_input_degree: equations.iter().map(Polynomial::degree).max().unwrap_or(0),
        min_fill_width_upper_bound: min_fill_width(values.len(), equations),
        witness_valid: equations
            .iter()
            .all(|equation| equation.evaluate(values) == 0),
    }
}

fn factor_base_polynomial(variable: &Polynomial, roots: [u64; 2]) -> Polynomial {
    variable
        .sub(&Polynomial::constant(variable.variables, roots[0]))
        .mul(&variable.sub(&Polynomial::constant(variable.variables, roots[1])))
}

fn scalar_systems(base_points: [Point; 2], target: Point) -> [SystemSummary; 2] {
    let roots = [affine(base_points[0]).0, affine(base_points[1]).0];
    let variables = 2;
    let x1 = Polynomial::variable(variables, 0);
    let x2 = Polynomial::variable(variables, 1);
    let target_x = Polynomial::constant(variables, affine(target).0);
    let u_equations = vec![
        factor_base_polynomial(&x1, roots),
        factor_base_polynomial(&x2, roots),
        polynomial_f3(&x1, &x2, &target_x, A, B),
    ];
    let u_values = roots;

    let w_roots = [w_from_x(roots[0]), w_from_x(roots[1])];
    let w1 = Polynomial::variable(variables, 0);
    let w2 = Polynomial::variable(variables, 1);
    let destination_a = neg_mod(2 * A);
    let destination_b = sub_mod(mul_mod(A, A), 4 * B);
    let destination_x1 = w1.add(&Polynomial::constant(variables, A));
    let destination_x2 = w2.add(&Polynomial::constant(variables, A));
    let destination_target =
        Polynomial::constant(variables, add_mod(w_from_x(affine(target).0), A));
    let w_equations = vec![
        factor_base_polynomial(&w1, w_roots),
        factor_base_polynomial(&w2, w_roots),
        polynomial_f3(
            &destination_x1,
            &destination_x2,
            &destination_target,
            destination_a,
            destination_b,
        ),
    ];
    [
        summarize("montgomery_u_semaev", &u_equations, &u_values),
        summarize("quotient_w_squarefree", &w_equations, &w_roots),
    ]
}

#[derive(Clone, Copy)]
enum ValuePolynomial {
    Variable(usize),
    Constant(u64),
}

impl ValuePolynomial {
    fn polynomial(self, variables: usize) -> Polynomial {
        match self {
            Self::Variable(index) => Polynomial::variable(variables, index),
            Self::Constant(value) => Polynomial::constant(variables, value),
        }
    }
}

fn addition_equations(
    variables: usize,
    left: (ValuePolynomial, ValuePolynomial),
    right: (ValuePolynomial, ValuePolynomial),
    output: (ValuePolynomial, ValuePolynomial),
    lambda_index: usize,
) -> Vec<Polynomial> {
    let x1 = left.0.polynomial(variables);
    let y1 = left.1.polynomial(variables);
    let x2 = right.0.polynomial(variables);
    let y2 = right.1.polynomial(variables);
    let x3 = output.0.polynomial(variables);
    let y3 = output.1.polynomial(variables);
    let lambda = Polynomial::variable(variables, lambda_index);
    vec![
        lambda.mul(&x2.sub(&x1)).sub(&y2.sub(&y1)),
        lambda
            .pow(2)
            .sub(&Polynomial::constant(variables, A))
            .sub(&x1)
            .sub(&x2)
            .sub(&x3),
        y3.sub(&lambda.mul(&x1.sub(&x3))).add(&y1),
    ]
}

fn curve_equation(variables: usize, x_index: usize, y_index: usize) -> Polynomial {
    let x = Polynomial::variable(variables, x_index);
    let y = Polynomial::variable(variables, y_index);
    y.pow(2)
        .sub(&x.pow(3))
        .sub(&x.pow(2).scale(A))
        .sub(&x.scale(B))
}

#[derive(Clone, Debug)]
struct TreeWitness {
    scalar_labels: [i64; 4],
    leaves: [Point; 4],
    balanced_nodes: [Point; 2],
    chain_nodes: [Point; 2],
    target: Point,
    balanced_slopes: [u64; 3],
    chain_slopes: [u64; 3],
}

fn select_tree_witness(generator: Point) -> TreeWitness {
    let positive = [scalar_mul(9, generator), scalar_mul(27, generator)];
    let choices = [
        positive[0],
        positive[1],
        negate(positive[0]),
        negate(positive[1]),
    ];
    let labels = [9, 27, -9, -27];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let leaves = [choices[a], choices[b], choices[c], choices[d]];
                    let Some((q12, lambda12)) = generic_add(leaves[0], leaves[1]) else {
                        continue;
                    };
                    let Some((q34, lambda34)) = generic_add(leaves[2], leaves[3]) else {
                        continue;
                    };
                    let Some((balanced_target, lambda_root)) = generic_add(q12, q34) else {
                        continue;
                    };
                    let Some((q123, lambda123)) = generic_add(q12, leaves[2]) else {
                        continue;
                    };
                    let Some((chain_target, lambda_chain_root)) = generic_add(q123, leaves[3])
                    else {
                        continue;
                    };
                    if balanced_target != chain_target {
                        continue;
                    }
                    return TreeWitness {
                        scalar_labels: [labels[a], labels[b], labels[c], labels[d]],
                        leaves,
                        balanced_nodes: [q12, q34],
                        chain_nodes: [q12, q123],
                        target: balanced_target,
                        balanced_slopes: [lambda12, lambda34, lambda_root],
                        chain_slopes: [lambda12, lambda123, lambda_chain_root],
                    };
                }
            }
        }
    }
    panic!("no generic four-leaf witness found")
}

fn tree_system(
    witness: &TreeWitness,
    balanced: bool,
    factor_roots: [u64; 2],
) -> (Vec<Polynomial>, Vec<u64>) {
    let variables = 15;
    let mut equations = Vec::new();
    for leaf in 0..4 {
        let x = Polynomial::variable(variables, 2 * leaf);
        equations.push(factor_base_polynomial(&x, factor_roots));
        equations.push(curve_equation(variables, 2 * leaf, 2 * leaf + 1));
    }
    equations.push(curve_equation(variables, 8, 9));
    equations.push(curve_equation(variables, 10, 11));

    let variable_point = |offset| {
        (
            ValuePolynomial::Variable(offset),
            ValuePolynomial::Variable(offset + 1),
        )
    };
    let constant_point = |point| {
        let (x, y) = affine(point);
        (ValuePolynomial::Constant(x), ValuePolynomial::Constant(y))
    };
    equations.extend(addition_equations(
        variables,
        variable_point(0),
        variable_point(2),
        variable_point(8),
        12,
    ));
    if balanced {
        equations.extend(addition_equations(
            variables,
            variable_point(4),
            variable_point(6),
            variable_point(10),
            13,
        ));
        equations.extend(addition_equations(
            variables,
            variable_point(8),
            variable_point(10),
            constant_point(witness.target),
            14,
        ));
    } else {
        equations.extend(addition_equations(
            variables,
            variable_point(8),
            variable_point(4),
            variable_point(10),
            13,
        ));
        equations.extend(addition_equations(
            variables,
            variable_point(10),
            variable_point(6),
            constant_point(witness.target),
            14,
        ));
    }

    let nodes = if balanced {
        witness.balanced_nodes
    } else {
        witness.chain_nodes
    };
    let slopes = if balanced {
        witness.balanced_slopes
    } else {
        witness.chain_slopes
    };
    let mut values = Vec::new();
    for point in witness.leaves {
        let (x, y) = affine(point);
        values.extend([x, y]);
    }
    for point in nodes {
        let (x, y) = affine(point);
        values.extend([x, y]);
    }
    values.extend(slopes);
    (equations, values)
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct StructuralReport {
    pub generator: (u64, u64),
    pub fibre_characteristic_checks: usize,
    pub fibre_norm_checks: usize,
    pub planted_checks: usize,
    pub negative_checks: usize,
    pub matrix_mutation_rejected: bool,
    pub tree_mutation_rejected: bool,
    pub selected_scalars: [i64; 4],
    pub target: (u64, u64),
    pub systems: Vec<SystemSummary>,
}

impl StructuralReport {
    pub fn semantic_receipt(&self) -> String {
        format!(
            "characteristic={};norm={};planted={};negative={};matrix_mutation={};tree_mutation={}",
            self.fibre_characteristic_checks,
            self.fibre_norm_checks,
            self.planted_checks,
            self.negative_checks,
            self.matrix_mutation_rejected,
            self.tree_mutation_rejected
        )
    }

    pub fn to_json(&self) -> String {
        let systems = self
            .systems
            .iter()
            .map(|system| {
                format!(
                    concat!(
                        "    {{\"name\":\"{}\",\"variables\":{},\"equations\":{},",
                        "\"nonzero_terms\":{},\"maximum_input_degree\":{},",
                        "\"min_fill_width_upper_bound\":{},\"witness_valid\":{}}}"
                    ),
                    system.name,
                    system.variables,
                    system.equations,
                    system.nonzero_terms,
                    system.maximum_input_degree,
                    system.min_fill_width_upper_bound,
                    system.witness_valid
                )
            })
            .collect::<Vec<_>>()
            .join(",\n");
        format!(
            concat!(
                "{{\n  \"schema\": \"ic.matrix_fiber_slope_tree/v1\",\n",
                "  \"fixture\": {{\"p\": {}, \"a\": {}, \"b\": {}, \"subgroup_order\": {}, ",
                "\"generator\": [ {}, {} ]}},\n",
                "  \"controls\": {{\"fibre_characteristic_checks\": {}, ",
                "\"fibre_norm_checks\": {}, \"planted_checks\": {}, \"negative_checks\": {}, ",
                "\"matrix_mutation_rejected\": {}, \"tree_mutation_rejected\": {}}},\n",
                "  \"tree_witness\": {{\"selected_scalars\": [{}, {}, {}, {}], ",
                "\"target\": [{}, {}]}},\n",
                "  \"systems\": [\n{}\n  ],\n",
                "  \"semantic_receipt\": \"{}\",\n",
                "  \"scope\": \"deterministic F_1019 structural qualification; no solver, timing, scaling, or ECDLP claim\"\n",
                "}}\n"
            ),
            P,
            A,
            B,
            SUBGROUP_ORDER,
            self.generator.0,
            self.generator.1,
            self.fibre_characteristic_checks,
            self.fibre_norm_checks,
            self.planted_checks,
            self.negative_checks,
            self.matrix_mutation_rejected,
            self.tree_mutation_rejected,
            self.selected_scalars[0],
            self.selected_scalars[1],
            self.selected_scalars[2],
            self.selected_scalars[3],
            self.target.0,
            self.target.1,
            systems,
            self.semantic_receipt(),
        )
    }
}

pub fn verify_report(report: &StructuralReport) -> Result<(), &'static str> {
    if report.fibre_characteristic_checks != (P - 1) as usize {
        return Err("incomplete fibre characteristic coverage");
    }
    if report.fibre_norm_checks != (4 * (SUBGROUP_ORDER - 1)) as usize {
        return Err("incomplete fibre norm coverage");
    }
    if report.planted_checks == 0 || report.negative_checks != 4 {
        return Err("relation controls incomplete");
    }
    if !report.matrix_mutation_rejected || !report.tree_mutation_rejected {
        return Err("corruption control failed");
    }
    if report.systems.len() != 4 || report.systems.iter().any(|system| !system.witness_valid) {
        return Err("system witness invalid");
    }
    if report.systems[0].maximum_input_degree != 4
        || report.systems[1].maximum_input_degree != 4
        || report.systems[2].maximum_input_degree != 3
        || report.systems[3].maximum_input_degree != 3
    {
        return Err("unexpected input-degree profile");
    }
    Ok(())
}

pub fn run_structural_experiment() -> StructuralReport {
    let generator = generator();
    let base_points = [scalar_mul(9, generator), scalar_mul(27, generator)];
    let planted_target = add_points(base_points[0], base_points[1]);
    let negative_target = scalar_mul(37, generator);

    let mut fibre_characteristic_checks = 0;
    for u in 1..P {
        let w = w_from_x(u);
        let matrix = [[0, neg_mod(1)], [1, w]];
        let square = [
            [
                add_mod(
                    mul_mod(matrix[0][0], matrix[0][0]),
                    mul_mod(matrix[0][1], matrix[1][0]),
                ),
                add_mod(
                    mul_mod(matrix[0][0], matrix[0][1]),
                    mul_mod(matrix[0][1], matrix[1][1]),
                ),
            ],
            [
                add_mod(
                    mul_mod(matrix[1][0], matrix[0][0]),
                    mul_mod(matrix[1][1], matrix[1][0]),
                ),
                add_mod(
                    mul_mod(matrix[1][0], matrix[0][1]),
                    mul_mod(matrix[1][1], matrix[1][1]),
                ),
            ],
        ];
        for row in 0..2 {
            for column in 0..2 {
                let identity = u64::from(row == column);
                assert_eq!(
                    add_mod(
                        sub_mod(square[row][column], mul_mod(w, matrix[row][column])),
                        identity
                    ),
                    0
                );
            }
        }
        assert_eq!(
            sub_mod(
                mul_mod(matrix[0][0], matrix[1][1]),
                mul_mod(matrix[0][1], matrix[1][0])
            ),
            1
        );
        assert_eq!(add_mod(matrix[0][0], matrix[1][1]), w);
        assert_eq!(add_mod(sub_mod(mul_mod(u, u), mul_mod(w, u)), 1), 0);
        fibre_characteristic_checks += 1;
    }

    let base_x = [affine(base_points[0]).0, affine(base_points[1]).0];
    let mut fibre_norm_checks = 0;
    for target_scalar in 1..SUBGROUP_ORDER {
        let target_x = affine(scalar_mul(target_scalar, generator)).0;
        for left_x in base_x {
            for right_x in base_x {
                let ws = [w_from_x(left_x), w_from_x(right_x), w_from_x(target_x)];
                let determinant = f3_operator(ws[0], ws[1], ws[2]).determinant();
                assert_eq!(
                    determinant,
                    direct_lift_product([left_x, right_x, target_x])
                );
                assert_eq!(determinant, pow_mod(quotient_h3(ws[0], ws[1], ws[2]), 4));
                fibre_norm_checks += 1;
            }
        }
    }

    let planted_w = [
        w_from_x(base_x[0]),
        w_from_x(base_x[1]),
        w_from_x(affine(planted_target).0),
    ];
    let planted_checks = [
        quotient_h3(planted_w[0], planted_w[1], planted_w[2]),
        f3_operator(planted_w[0], planted_w[1], planted_w[2]).determinant(),
    ]
    .into_iter()
    .filter(|value| *value == 0)
    .count();

    let negative_w = w_from_x(affine(negative_target).0);
    let negative_checks = base_x
        .into_iter()
        .flat_map(|left| base_x.into_iter().map(move |right| (left, right)))
        .filter(|(left, right)| quotient_h3(w_from_x(*left), w_from_x(*right), negative_w) != 0)
        .count();

    let mut corrupted = f3_operator(w_from_x(base_x[0]), w_from_x(base_x[0]), negative_w);
    let original_determinant = corrupted.determinant();
    assert_ne!(original_determinant, 0);
    let matrix_mutation_rejected = (0..8).any(|row| {
        (0..8).any(|column| {
            (1..P).any(|delta| {
                corrupted.0[row][column] = add_mod(corrupted.0[row][column], delta);
                let rejected = corrupted.determinant() != original_determinant;
                corrupted.0[row][column] = sub_mod(corrupted.0[row][column], delta);
                rejected
            })
        })
    });

    let witness = select_tree_witness(generator);
    let factor_roots = base_x;
    let (balanced_equations, balanced_values) = tree_system(&witness, true, factor_roots);
    let (chain_equations, chain_values) = tree_system(&witness, false, factor_roots);
    let balanced = summarize(
        "montgomery_slope_balanced_4leaf",
        &balanced_equations,
        &balanced_values,
    );
    let chain = summarize(
        "montgomery_slope_left_deep_4leaf",
        &chain_equations,
        &chain_values,
    );
    let mut corrupted_balanced_values = balanced_values.clone();
    corrupted_balanced_values[14] = add_mod(corrupted_balanced_values[14], 1);
    let tree_mutation_rejected = balanced_equations
        .iter()
        .any(|equation| equation.evaluate(&corrupted_balanced_values) != 0);

    let [u_system, w_system] = scalar_systems(base_points, planted_target);
    let report = StructuralReport {
        generator: affine(generator),
        fibre_characteristic_checks,
        fibre_norm_checks,
        planted_checks,
        negative_checks,
        matrix_mutation_rejected,
        tree_mutation_rejected,
        selected_scalars: witness.scalar_labels,
        target: affine(witness.target),
        systems: vec![u_system, w_system, balanced, chain],
    };
    verify_report(&report).expect("structural experiment failed its frozen controls");
    report
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_structural_controls_pass() {
        let report = run_structural_experiment();
        verify_report(&report).unwrap();
        assert_eq!(report.fibre_characteristic_checks, 1018);
        assert_eq!(report.fibre_norm_checks, 1000);
        assert_eq!(report.negative_checks, 4);
        assert!(report.systems.iter().all(|system| system.witness_valid));
    }

    #[test]
    fn report_mutation_is_rejected() {
        let mut report = run_structural_experiment();
        report.fibre_norm_checks -= 1;
        assert_eq!(
            verify_report(&report),
            Err("incomplete fibre norm coverage")
        );
    }

    #[test]
    fn emitted_json_has_no_timing_or_solver_fields() {
        let json = run_structural_experiment().to_json();
        assert!(json.contains("ic.matrix_fiber_slope_tree/v1"));
        assert!(!json.contains("wall_time"));
        assert!(!json.contains("solving_degree"));
    }
}

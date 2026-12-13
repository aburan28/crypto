mod msolve;

use hmac::{Hmac, Mac};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;
use std::path::Path;

type Matrix = Vec<Vec<u32>>;
type Pencil = Vec<Matrix>;
type Point = Option<(u32, u32)>;
type HmacSha256 = Hmac<Sha256>;

const PROTOCOL: &str = "PRIMEFIELD-IC-KERNEL-INCIDENCE-019";
const MASTER_HEX: &str = "275c961d3a8402e44bfcec2dab92329f97366320798f022258b0f39aaa8e84dd";
const CURVE_DIGEST: &str = "56c7b15db7128152625d94824c192711f9d2a0c09623f36b8dbab1f11d0bcc51";
const RANDOM_DIGEST: &str = "a7fffc8e6832367a0b5d0907204e09bb46936a5e9efd09d42d532ebc228ce974";
const TOY_DIGEST: &str = "eda59bce442c759641cb17a56b43875a9b272be11e475345f554ace451f36df1";
const FROZEN_INPUTS_DIGEST: &str =
    "48e7626c6131e779aaf91078102980fa384234267c3dc43bbf3aa809f3fbeaac";

fn reject(message: &str) -> ! {
    eprintln!("kernel-incidence-verifier: {message}");
    std::process::exit(2);
}

fn power(mut value: u32, mut exponent: u32, p: u32) -> u32 {
    let mut product = 1_u64;
    let mut base = u64::from(value % p);
    while exponent > 0 {
        if exponent % 2 == 1 {
            product = product * base % u64::from(p);
        }
        base = base * base % u64::from(p);
        exponent /= 2;
    }
    value = product as u32;
    value
}

fn inverse(value: u32, p: u32) -> u32 {
    assert_ne!(value, 0);
    power(value, p - 2, p)
}

fn rank(input: &Matrix, p: u32) -> usize {
    if input.is_empty() {
        return 0;
    }
    let mut matrix = input.clone();
    let mut next_row = 0;
    for column in 0..matrix[0].len() {
        let Some(pivot) = (next_row..matrix.len()).find(|&row| matrix[row][column] != 0) else {
            continue;
        };
        matrix.swap(next_row, pivot);
        let scale = inverse(matrix[next_row][column], p);
        for entry in &mut matrix[next_row] {
            *entry = ((*entry as u64 * scale as u64) % u64::from(p)) as u32;
        }
        for row in 0..matrix.len() {
            if row == next_row || matrix[row][column] == 0 {
                continue;
            }
            let factor = matrix[row][column];
            for j in 0..matrix[row].len() {
                let subtract = (factor as u64 * matrix[next_row][j] as u64) % u64::from(p);
                matrix[row][j] = (matrix[row][j] + p - subtract as u32) % p;
            }
        }
        next_row += 1;
        if next_row == matrix.len() {
            break;
        }
    }
    next_row
}

fn zero_matrix(rows: usize, columns: usize) -> Matrix {
    (0..rows).map(|_| vec![0; columns]).collect()
}

fn unit_matrix(size: usize) -> Matrix {
    let mut matrix = zero_matrix(size, size);
    for (index, row) in matrix.iter_mut().enumerate() {
        row[index] = 1;
    }
    matrix
}

fn multiply(left: &Matrix, right: &Matrix, p: u32) -> Matrix {
    assert_eq!(left[0].len(), right.len());
    let mut product = zero_matrix(left.len(), right[0].len());
    for row in 0..left.len() {
        for inner in 0..right.len() {
            for column in 0..right[0].len() {
                product[row][column] = ((product[row][column] as u64
                    + left[row][inner] as u64 * right[inner][column] as u64)
                    % u64::from(p)) as u32;
            }
        }
    }
    product
}

fn keyed_bytes(message: &str) -> [u8; 32] {
    let key = hex::decode(MASTER_HEX).expect("master seed hex");
    let mut engine = HmacSha256::new_from_slice(&key).expect("HMAC key");
    engine.update(message.as_bytes());
    engine.finalize().into_bytes().into()
}

fn keyed_mod(message: &str, modulus: usize) -> usize {
    keyed_bytes(message).iter().fold(0, |accumulator, byte| {
        (accumulator * 256 + *byte as usize) % modulus
    })
}

fn chart_matrix(p: u32, d: usize, side: &str) -> Matrix {
    let stream = |factor: &str, entry: usize, modulus: usize| {
        keyed_mod(
            &format!(
                "primefield-ic-fraction-free-schur/chart/v1\0{p}/{d}/0/{side}/{factor}/{entry}"
            ),
            modulus,
        )
    };
    let mut permutation: Vec<usize> = (0..d).collect();
    for (entry, end) in (1..d).rev().enumerate() {
        let choice = stream("permutation", entry, end + 1);
        permutation.swap(end, choice);
    }
    let mut permutation_matrix = zero_matrix(d, d);
    for (row, column) in permutation.into_iter().enumerate() {
        permutation_matrix[row][column] = 1;
    }
    let mut lower = unit_matrix(d);
    let mut upper = unit_matrix(d);
    for row in 0..d {
        for (column, entry) in lower[row].iter_mut().enumerate().take(row) {
            *entry = stream("lower", row * d + column, p as usize) as u32;
        }
        for (column, entry) in upper[row].iter_mut().enumerate().skip(row + 1) {
            *entry = stream("upper", row * d + column, p as usize) as u32;
        }
    }
    let output = multiply(&multiply(&permutation_matrix, &lower, p), &upper, p);
    assert_eq!(rank(&output, p), d);
    output
}

fn roots_of_unity_with_split_fiber(p: u32, n: u32, a: u32, b: u32) -> Vec<u32> {
    let mut roots = Vec::new();
    for x in 1..p {
        if power(x, n, p) != 1 {
            continue;
        }
        let value =
            ((x as u64 * x as u64 % u64::from(p) * x as u64 + a as u64 * x as u64 + b as u64)
                % u64::from(p)) as u32;
        if value != 0 && power(value, (p - 1) / 2, p) == 1 {
            roots.push(x);
        }
    }
    roots
}

fn product_polynomials(left: &[u32], right: &[u32], p: u32) -> Vec<u32> {
    let mut result = vec![0; left.len() + right.len() - 1];
    for (i, &left_value) in left.iter().enumerate() {
        for (j, &right_value) in right.iter().enumerate() {
            result[i + j] = ((result[i + j] as u64 + left_value as u64 * right_value as u64)
                % u64::from(p)) as u32;
        }
    }
    result
}

fn modulus_for_roots(roots: &[u32], p: u32) -> Vec<u32> {
    let mut polynomial = vec![1];
    for &root in roots {
        let mut next = vec![0; polynomial.len() + 1];
        for (degree, &coefficient) in polynomial.iter().enumerate() {
            next[degree] =
                (next[degree] + p - ((root as u64 * coefficient as u64) % u64::from(p)) as u32) % p;
            next[degree + 1] = (next[degree + 1] + coefficient) % p;
        }
        polynomial = next;
    }
    polynomial
}

fn remainder(polynomial: &[u32], modulus: &[u32], p: u32) -> Vec<u32> {
    let degree = modulus.len() - 1;
    let mut work = polynomial.to_vec();
    while work.len() > degree {
        let lead = *work.last().expect("polynomial entry");
        let offset = work.len() - modulus.len();
        for (index, &coefficient) in modulus.iter().enumerate() {
            let subtract = (lead as u64 * coefficient as u64) % u64::from(p);
            work[offset + index] = (work[offset + index] + p - subtract as u32) % p;
        }
        work.pop();
    }
    work.resize(degree, 0);
    work
}

fn multiplication_operator(polynomial: &[u32], modulus: &[u32], p: u32) -> Matrix {
    let dimension = modulus.len() - 1;
    let columns: Vec<Vec<u32>> = (0..dimension)
        .map(|column| {
            let mut shifted = vec![0; column];
            shifted.extend_from_slice(polynomial);
            remainder(&shifted, modulus, p)
        })
        .collect();
    let mut operator = zero_matrix(dimension, dimension);
    for (row_index, row) in operator.iter_mut().enumerate() {
        for (entry, column) in row.iter_mut().zip(&columns) {
            *entry = column[row_index];
        }
    }
    operator
}

fn curve_matrix(parameters: [u32; 3]) -> Matrix {
    let (p, a, b) = (31_u32, 5_u32, 10_u32);
    let roots = roots_of_unity_with_split_fiber(p, 5, a, b);
    assert_eq!(roots.len(), 5);
    let [a1, a2, b0] = parameters;
    let a0 =
        (6 * (5 + b0) + p - (5 * a1) % p + p - ((25_u64 * a2 as u64) % u64::from(p)) as u32) % p;
    let polynomial_a = [a0, a1, a2];
    let polynomial_b = [b0, 1];
    let polynomial_bf = product_polynomials(&polynomial_b, &[b, a, 0, 1], p);
    let modulus = modulus_for_roots(&roots, p);
    let ma = multiplication_operator(&polynomial_a, &modulus, p);
    let mb = multiplication_operator(&polynomial_b, &modulus, p);
    let mbf = multiplication_operator(&polynomial_bf, &modulus, p);
    let mut matrix = Vec::new();
    for row in 0..roots.len() {
        let mut entries = ma[row].clone();
        entries.extend_from_slice(&mbf[row]);
        matrix.push(entries);
    }
    for row in 0..roots.len() {
        let mut entries = mb[row].clone();
        entries.extend_from_slice(&ma[row]);
        matrix.push(entries);
    }
    matrix
}

fn pencil_from_evaluator<F>(p: u32, evaluator: F) -> Pencil
where
    F: Fn([u32; 3]) -> Matrix,
{
    let origin = evaluator([0, 0, 0]);
    let mut pencil = vec![origin.clone()];
    for point in [[1, 0, 0], [0, 1, 0], [0, 0, 1]] {
        let value = evaluator(point);
        let mut coefficient = zero_matrix(origin.len(), origin.len());
        for row in 0..origin.len() {
            for column in 0..origin.len() {
                coefficient[row][column] = (value[row][column] + p - origin[row][column]) % p;
            }
        }
        pencil.push(coefficient);
    }
    pencil
}

fn random_nonzero(coefficient: usize, row: usize, column: usize) -> u32 {
    for retry in 0.. {
        let label = format!(
            "primefield-ic-fraction-free-schur/random-pencil/v1\031/5/fresh/{coefficient}/{row}/{column}/retry/{retry}"
        );
        let value = keyed_mod(&label, 31) as u32;
        if value != 0 {
            return value;
        }
    }
    unreachable!()
}

fn randomize_support(source: &Pencil) -> Pencil {
    source
        .iter()
        .enumerate()
        .map(|(coefficient, matrix)| {
            matrix
                .iter()
                .enumerate()
                .map(|(row, entries)| {
                    entries
                        .iter()
                        .enumerate()
                        .map(|(column, &entry)| {
                            if entry == 0 {
                                0
                            } else {
                                random_nonzero(coefficient, row, column)
                            }
                        })
                        .collect()
                })
                .collect()
        })
        .collect()
}

fn toy_scalar(component: &str, index: usize, retry: usize) -> u32 {
    keyed_mod(
        &format!(
            "primefield-ic-fraction-free-schur/toy/v1\0toy-p7-d6-nullity4/{component}/{index}/retry/{retry}"
        ),
        7,
    ) as u32
}

fn toy_array(component: &str, rows: usize, columns: usize, retry: usize) -> Matrix {
    (0..rows)
        .map(|row| {
            (0..columns)
                .map(|column| toy_scalar(component, row * columns + column, retry))
                .collect()
        })
        .collect()
}

fn toy_pencil() -> Pencil {
    let directions: Vec<Matrix> = (1..=3)
        .map(|index| toy_array(&format!("M{index}"), 6, 6, 0))
        .collect();
    let planted = [
        toy_scalar("planted_t", 0, 0),
        toy_scalar("planted_t", 1, 0),
        toy_scalar("planted_t", 2, 0),
    ];
    let mut retry = 0;
    let left = loop {
        let candidate = toy_array("X", 6, 2, retry);
        if rank(&candidate, 7) == 2 {
            break candidate;
        }
        retry += 1;
    };
    retry = 0;
    let right = loop {
        let candidate = toy_array("Y", 2, 6, retry);
        if rank(&candidate, 7) == 2 {
            break candidate;
        }
        retry += 1;
    };
    let planted_matrix = multiply(&left, &right, 7);
    let mut constant = zero_matrix(6, 6);
    for row in 0..6 {
        for column in 0..6 {
            let offset = (0..3).fold(0_u32, |sum, index| {
                (sum + planted[index] * directions[index][row][column]) % 7
            });
            constant[row][column] = (planted_matrix[row][column] + 7 - offset) % 7;
        }
    }
    let mut pencil = vec![constant];
    pencil.extend(directions);
    pencil
}

fn canonical_digest(pencil: &Pencil) -> String {
    format!(
        "{:x}",
        Sha256::digest(serde_json::to_vec(pencil).expect("serialize pencil"))
    )
}

fn transform(pencil: &Pencil, p: u32) -> Pencil {
    let dimension = pencil[0].len();
    let left = chart_matrix(p, dimension, "left");
    let right = chart_matrix(p, dimension, "right");
    pencil
        .iter()
        .map(|coefficient| multiply(&multiply(&left, coefficient, p), &right, p))
        .collect()
}

fn append_term(terms: &mut Vec<String>, coefficient: u32, monomial: &str) {
    match (coefficient, monomial.is_empty()) {
        (0, _) => {}
        (value, true) => terms.push(value.to_string()),
        (1, false) => terms.push(monomial.to_owned()),
        (value, false) => terms.push(format!("{value}*{monomial}")),
    }
}

fn canonical_system(pencil: &Pencil, p: u32) -> (String, usize, usize) {
    let dimension = pencil[0].len();
    let target_rank = dimension - 4;
    let mut variables = Vec::new();
    for row in 0..target_rank {
        for column in 0..4 {
            variables.push(format!("z{row}_{column}"));
        }
    }
    variables.extend(["a1".to_owned(), "a2".to_owned(), "b0".to_owned()]);
    let parameter = ["", "a1", "a2", "b0"];
    let mut equations = Vec::new();
    for row in 0..dimension {
        for graph_column in 0..4 {
            let mut terms = Vec::new();
            for (source_column, _) in pencil[0][row].iter().enumerate().take(target_rank) {
                let z = format!("z{source_column}_{graph_column}");
                for coefficient in 0..4 {
                    let monomial = if coefficient == 0 {
                        z.clone()
                    } else {
                        format!("{}*{z}", parameter[coefficient])
                    };
                    append_term(
                        &mut terms,
                        pencil[coefficient][row][source_column],
                        &monomial,
                    );
                }
            }
            for coefficient in 0..4 {
                append_term(
                    &mut terms,
                    pencil[coefficient][row][target_rank + graph_column],
                    parameter[coefficient],
                );
            }
            equations.push(if terms.is_empty() {
                "0".to_owned()
            } else {
                terms.join("+")
            });
        }
    }
    for name in ["a1", "a2", "b0"] {
        equations.push(format!("{name}^{p}+{}*{name}", p - 1));
    }
    (
        format!("{}\n{p}\n{}\n", variables.join(", "), equations.join(",\n")),
        variables.len(),
        equations.len(),
    )
}

fn bytes_digest(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

fn evaluate(pencil: &Pencil, parameters: [u32; 3], p: u32) -> Matrix {
    let weights = [1, parameters[0], parameters[1], parameters[2]];
    let dimension = pencil[0].len();
    let mut matrix = zero_matrix(dimension, dimension);
    for row in 0..dimension {
        for column in 0..dimension {
            matrix[row][column] = (0..4).fold(0, |sum, index| {
                ((sum as u64 + weights[index] as u64 * pencil[index][row][column] as u64)
                    % u64::from(p)) as u32
            });
        }
    }
    matrix
}

fn graph_system_has_solution(matrix: &Matrix, r: usize, p: u32) -> bool {
    let left: Matrix = matrix.iter().map(|row| row[..r].to_vec()).collect();
    let left_rank = rank(&left, p);
    for graph_column in 0..4 {
        let augmented: Matrix = matrix
            .iter()
            .map(|row| {
                let mut values = row[..r].to_vec();
                values.push(row[r + graph_column]);
                values
            })
            .collect();
        if rank(&augmented, p) != left_rank {
            return false;
        }
    }
    true
}

fn curve_points() -> Vec<(u32, u32)> {
    let mut points = Vec::new();
    for x in roots_of_unity_with_split_fiber(31, 5, 5, 10) {
        let rhs = ((x as u64 * x as u64 % 31 * x as u64 + 5 * x as u64 + 10) % 31) as u32;
        for y in 0..31 {
            if y * y % 31 == rhs {
                points.push((x, y));
            }
        }
    }
    points.sort_unstable();
    points
}

fn section_zero_ids(parameters: [u32; 3]) -> Vec<usize> {
    let [a1, a2, b0] = parameters;
    let a0 = (6 * (5 + b0) + 31 - 5 * a1 % 31 + 31 - 25 * a2 % 31) % 31;
    curve_points()
        .iter()
        .enumerate()
        .filter_map(|(index, &(x, y))| {
            let value = (a0 + a1 * x + a2 * x % 31 * x + (b0 + x) * y) % 31;
            (value == 0).then_some(index)
        })
        .collect()
}

fn add_points(left: Point, right: Point) -> Point {
    let (p, a) = (31_u32, 5_u32);
    let (Some((x1, y1)), Some((x2, y2))) = (left, right) else {
        return left.or(right);
    };
    if x1 == x2 && (y1 + y2) % p == 0 {
        return None;
    }
    let slope = if (x1, y1) == (x2, y2) {
        if y1 == 0 {
            return None;
        }
        (3 * x1 % p * x1 + a) % p * inverse(2 * y1 % p, p) % p
    } else {
        (y2 + p - y1) % p * inverse((x2 + p - x1) % p, p) % p
    };
    let x3 = (slope * slope + 2 * p - x1 - x2) % p;
    let y3 = (slope * ((x1 + p - x3) % p) + p - y1) % p;
    Some((x3, y3))
}

fn replay_ids(ids: &[usize]) -> Point {
    let points = curve_points();
    ids.iter()
        .fold(None, |sum, &index| add_points(sum, Some(points[index])))
}

fn arm_data(arm: &str) -> Result<(u32, Pencil, &'static str), String> {
    match arm {
        "candidate" => Ok((31, pencil_from_evaluator(31, curve_matrix), CURVE_DIGEST)),
        "random" => {
            let curve = pencil_from_evaluator(31, curve_matrix);
            Ok((31, randomize_support(&curve), RANDOM_DIGEST))
        }
        "toy" => Ok((7, toy_pencil(), TOY_DIGEST)),
        _ => Err("arm must be candidate, random, or toy".to_owned()),
    }
}

fn canonical_names(dimension: usize) -> BTreeSet<String> {
    let rank = dimension - 4;
    let mut names = BTreeSet::new();
    for row in 0..rank {
        for column in 0..4 {
            names.insert(format!("z{row}_{column}"));
        }
    }
    names.extend(["a1".to_owned(), "a2".to_owned(), "b0".to_owned()]);
    names
}

fn assigned(assignment: &BTreeMap<String, u32>, name: &str) -> Result<u32, String> {
    assignment
        .get(name)
        .copied()
        .ok_or_else(|| format!("assignment omits {name}"))
}

fn replay_solver_assignment(
    arm: &str,
    source: &Pencil,
    transformed: &Pencil,
    p: u32,
    assignment: &BTreeMap<String, u32>,
) -> Result<Value, String> {
    let dimension = source[0].len();
    let target_rank = dimension - 4;
    let parameters = [
        assigned(assignment, "a1")?,
        assigned(assignment, "a2")?,
        assigned(assignment, "b0")?,
    ];
    if parameters
        .iter()
        .any(|&value| value >= p || power(value, p, p) != value)
    {
        return Err("assignment violates a parameter field equation".to_owned());
    }
    let matrix = evaluate(transformed, parameters, p);
    let mut failed_equations = Vec::new();
    for (row, matrix_row) in matrix.iter().enumerate() {
        for graph_column in 0..4 {
            let mut residual = matrix_row[target_rank + graph_column];
            for (source_column, coefficient) in matrix_row.iter().take(target_rank).enumerate() {
                let z = assigned(assignment, &format!("z{source_column}_{graph_column}"))?;
                residual = ((u64::from(residual) + u64::from(*coefficient) * u64::from(z))
                    % u64::from(p)) as u32;
            }
            if residual != 0 {
                failed_equations.push([row, graph_column, residual as usize]);
            }
        }
    }
    if !failed_equations.is_empty() {
        return Err(format!(
            "assignment fails {} kernel-incidence equations",
            failed_equations.len()
        ));
    }
    let original = evaluate(source, parameters, p);
    let original_rank = rank(&original, p);
    let transformed_rank = rank(&matrix, p);
    if original_rank != target_rank || transformed_rank != target_rank {
        return Err(format!(
            "assignment has ranks {original_rank}/{transformed_rank}, expected {target_rank}"
        ));
    }
    if !graph_system_has_solution(&matrix, target_rank, p) {
        return Err("assignment is not in the frozen graph chart".to_owned());
    }
    let mut ids = Vec::new();
    let mut group_sum = Value::Null;
    if arm == "candidate" {
        ids = section_zero_ids(parameters);
        if ids.len() != 4 || replay_ids(&ids) != Some((5, 6)) {
            return Err("candidate assignment fails factor-base/group replay".to_owned());
        }
        group_sum = json!([5, 6]);
    }
    Ok(json!({
        "parameters": parameters,
        "kernel_equations_checked": 4 * dimension,
        "field_equations_checked": 3,
        "failed_equations": failed_equations,
        "original_rank": original_rank,
        "transformed_rank": transformed_rank,
        "graph_member": true,
        "factor_base_ids": ids,
        "group_sum": group_sum
    }))
}

fn parse_solver_report(arm: &str, output: &str) -> Result<Value, String> {
    let (p, source, expected_digest) = arm_data(arm)?;
    let digest = canonical_digest(&source);
    if digest != expected_digest {
        return Err(format!(
            "pencil digest mismatch: expected {expected_digest}, got {digest}"
        ));
    }
    let dimension = source[0].len();
    let transformed = transform(&source, p);
    let names = canonical_names(dimension);
    let extraction = msolve::extract_models(output, p, &names)?;
    let mut projected = BTreeSet::<[u32; 3]>::new();
    let mut duplicate_projected_triples = 0_usize;
    let mut replays = Vec::new();
    let mut validation_errors = Vec::new();
    for assignment in &extraction.assignments {
        let parameters = [
            assigned(assignment, "a1")?,
            assigned(assignment, "a2")?,
            assigned(assignment, "b0")?,
        ];
        if !projected.insert(parameters) {
            duplicate_projected_triples += 1;
        }
        match replay_solver_assignment(arm, &source, &transformed, p, assignment) {
            Ok(replay) => replays.push(replay),
            Err(error) => validation_errors.push(format!("{parameters:?}: {error}")),
        }
    }
    let projected = projected.into_iter().collect::<Vec<_>>();
    let expected = match arm {
        "candidate" => Some(vec![[13, 18, 5], [20, 13, 28], [21, 29, 0]]),
        "toy" => Some(vec![[6, 0, 3]]),
        "random" => None,
        _ => unreachable!(),
    };
    if let Some(expected) = &expected {
        if &projected != expected {
            validation_errors.push("projected triples differ from the frozen oracle".to_owned());
        }
    }
    if duplicate_projected_triples != 0 {
        validation_errors.push("multiple full assignments project to one triple".to_owned());
    }
    let decision = if validation_errors.is_empty() {
        "COMPLETE"
    } else {
        "SEMANTIC_MISMATCH"
    };
    Ok(json!({
        "schema": "primefield-ic-kernel-incidence-extraction/v1",
        "protocol_id": PROTOCOL,
        "arm": arm,
        "p": p,
        "dimension": dimension,
        "target_rank": dimension - 4,
        "pencil_sha256": digest,
        "algebraic_closure_empty": extraction.algebraic_closure_empty,
        "quotient_dimension": extraction.quotient_dimension,
        "elimination_degree": extraction.elimination_degree,
        "base_field_parameter_roots": extraction.base_field_parameter_roots,
        "full_assignments": extraction.assignments.len(),
        "variable_order": extraction.variable_order,
        "linear_form": extraction.linear_form,
        "extra_solver_variables": extraction.extra_solver_variables,
        "projected_triples": projected,
        "expected_projected_triples": expected,
        "duplicate_projected_triples": duplicate_projected_triples,
        "replays": replays,
        "validation_errors": validation_errors,
        "decision": decision
    }))
}

fn census(arm: &str) -> Value {
    let (p, raw, expected) = arm_data(arm).unwrap_or_else(|error| reject(&error));
    let digest = canonical_digest(&raw);
    if digest != expected {
        reject(&format!(
            "pencil digest mismatch: expected {expected}, got {digest}"
        ));
    }
    let transformed = transform(&raw, p);
    let dimension = raw[0].len();
    let target_rank = dimension - 4;
    let mut histogram = vec![0_u64; dimension + 1];
    let mut rank_below = Vec::<[u32; 3]>::new();
    let mut rank_equal = Vec::<[u32; 3]>::new();
    let mut graph_members = Vec::<[u32; 3]>::new();
    let mut lower_rank_graph_members = Vec::<[u32; 3]>::new();
    for a1 in 0..p {
        for a2 in 0..p {
            for b0 in 0..p {
                let parameters = [a1, a2, b0];
                let matrix = evaluate(&transformed, parameters, p);
                let matrix_rank = rank(&matrix, p);
                histogram[matrix_rank] += 1;
                let in_graph = graph_system_has_solution(&matrix, target_rank, p);
                if matrix_rank < target_rank {
                    rank_below.push(parameters);
                    if in_graph {
                        lower_rank_graph_members.push(parameters);
                    }
                }
                if matrix_rank == target_rank {
                    rank_equal.push(parameters);
                    if in_graph {
                        graph_members.push(parameters);
                    }
                }
            }
        }
    }
    let mut validation_errors = Vec::<String>::new();
    let mut witness_rows = Vec::new();
    if arm == "candidate" {
        let expected_parameters = [[13, 18, 5], [20, 13, 28], [21, 29, 0]];
        if graph_members != expected_parameters {
            validation_errors
                .push("candidate graph census differs from frozen direct triples".to_owned());
        }
        let expected_ids = [vec![3, 5, 7, 9], vec![1, 3, 4, 6], vec![2, 4, 6, 9]];
        for (parameters, ids) in expected_parameters.into_iter().zip(expected_ids) {
            let recovered = section_zero_ids(parameters);
            if recovered != ids || replay_ids(&ids) != Some((5, 6)) {
                validation_errors.push(
                    "candidate witness IDs or group replay differ from frozen evaluator".to_owned(),
                );
            }
            witness_rows.push(json!({
                "parameters": parameters,
                "ids": ids,
                "group_sum": [5, 6]
            }));
        }
    }
    if arm == "toy" && graph_members != [[6, 0, 3]] {
        validation_errors.push("toy graph census differs from planted triple".to_owned());
    }
    if !rank_below.is_empty() {
        validation_errors
            .push("rank-below-target census point invalidates the chart model".to_owned());
    }
    let decision = if validation_errors.is_empty() {
        "CENSUS_PASS"
    } else {
        "INVALID_EXPERIMENT"
    };
    json!({
        "schema": "primefield-ic-kernel-incidence-census/v1",
        "protocol_id": PROTOCOL,
        "arm": arm,
        "p": p,
        "dimension": dimension,
        "target_rank": target_rank,
        "triples_enumerated": u64::from(p).pow(3),
        "pencil_sha256": digest,
        "rank_histogram": histogram,
        "rank_below_target": rank_below,
        "rank_equal_target": rank_equal,
        "graph_members": graph_members,
        "lower_rank_graph_members": lower_rank_graph_members,
        "witnesses": witness_rows,
        "validation_errors": validation_errors,
        "decision": decision
    })
}

fn completed_projection_matches_census(extraction: &Value, census: &Value) -> bool {
    extraction["decision"] != "COMPLETE"
        || (census["decision"] == "CENSUS_PASS"
            && extraction["projected_triples"] == census["graph_members"])
}

fn census_is_admissible(census: &Value) -> bool {
    census["decision"] == "CENSUS_PASS"
        && census["rank_below_target"]
            .as_array()
            .is_some_and(Vec::is_empty)
}

fn extraction_from_path(arm: &str, path: &Path) -> Value {
    let report = fs::read_to_string(path)
        .map_err(|error| format!("read msolve output: {error}"))
        .and_then(|output| parse_solver_report(arm, &output));
    report.unwrap_or_else(|error| {
        json!({
            "schema": "primefield-ic-kernel-incidence-extraction/v1",
            "protocol_id": PROTOCOL,
            "arm": arm,
            "validation_errors": [error],
            "decision": "INCOMPLETE"
        })
    })
}

fn read_json(path: &Path) -> Result<Value, String> {
    let bytes = fs::read(path).map_err(|error| format!("read {}: {error}", path.display()))?;
    serde_json::from_slice(&bytes).map_err(|error| format!("parse {}: {error}", path.display()))
}

fn unique_counter(log: &str, label: &str) -> Result<Option<u64>, String> {
    let mut values = Vec::new();
    for line in log.lines() {
        let trimmed = line.trim();
        if let Some(rest) = trimmed.strip_prefix(label) {
            let token = rest
                .split_whitespace()
                .next()
                .ok_or_else(|| format!("counter {label} has no value"))?;
            values.push(
                token
                    .parse::<u64>()
                    .map_err(|_| format!("counter {label} is not an unsigned integer"))?,
            );
        }
    }
    match values.as_slice() {
        [] => Ok(None),
        [value] => Ok(Some(*value)),
        _ => Err(format!("counter {label} occurs more than once")),
    }
}

fn counter_report(arm: &str, log: &str) -> Result<Value, String> {
    let variables = unique_counter(log, "#variables")?;
    let equations = unique_counter(log, "#equations")?;
    let characteristic = unique_counter(log, "field characteristic")?;
    let threads = unique_counter(log, "#threads")?;
    let basis_terms = unique_counter(log, "#terms in basis")?;
    let pairs_reduced = unique_counter(log, "#pairs reduced")?;
    let rows_reduced = unique_counter(log, "#rows reduced")?;
    let zero_reductions = unique_counter(log, "#zero reductions")?;
    let ideal_degree = unique_counter(log, "degree of ideal")?;
    let elimination_degree = unique_counter(log, "deg. elim. pol.")?;
    let complete = [
        variables,
        equations,
        characteristic,
        threads,
        basis_terms,
        pairs_reduced,
        rows_reduced,
        zero_reductions,
        ideal_degree,
        elimination_degree,
    ]
    .iter()
    .all(Option::is_some);
    Ok(json!({
        "schema": "primefield-ic-kernel-incidence-msolve-counters/v1",
        "protocol_id": PROTOCOL,
        "arm": arm,
        "variables": variables,
        "equations": equations,
        "field_characteristic": characteristic,
        "threads": threads,
        "basis_terms": basis_terms,
        "pairs_reduced": pairs_reduced,
        "rows_reduced": rows_reduced,
        "zero_reductions": zero_reductions,
        "ideal_degree": ideal_degree,
        "elimination_degree": elimination_degree,
        "decision": if complete { "COUNTERS_COMPLETE" } else { "COUNTERS_INCOMPLETE" }
    }))
}

fn audit_run(
    arm: &str,
    producer_directory: &Path,
    solver_output: &Path,
    solver_log: &Path,
    counters_path: &Path,
    extraction_path: &Path,
    census_path: &Path,
) -> Value {
    let mut errors = Vec::new();
    let (p, source, expected_source_digest) = match arm_data(arm) {
        Ok(data) => data,
        Err(error) => {
            return json!({
                "schema": "primefield-ic-kernel-incidence-audit/v1",
                "protocol_id": PROTOCOL,
                "arm": arm,
                "validation_errors": [error],
                "decision": "AUDIT_REJECTED"
            });
        }
    };
    let transformed = transform(&source, p);
    let source_bytes = serde_json::to_vec(&source).expect("source pencil JSON");
    let transformed_bytes = serde_json::to_vec(&transformed).expect("transformed pencil JSON");
    let source_digest = bytes_digest(&source_bytes);
    let transformed_digest = bytes_digest(&transformed_bytes);
    let (system, variables, equations) = canonical_system(&transformed, p);
    let system_digest = bytes_digest(system.as_bytes());
    if source_digest != expected_source_digest {
        errors.push("independent source-pencil digest differs from the frozen digest".to_owned());
    }
    for (name, expected) in [
        ("source-pencil.json", source_bytes.as_slice()),
        ("transformed-pencil.json", transformed_bytes.as_slice()),
        ("system.ms", system.as_bytes()),
    ] {
        match fs::read(producer_directory.join(name)) {
            Ok(actual) if actual == expected => {}
            Ok(_) => errors.push(format!("{name} differs from independent reconstruction")),
            Err(error) => errors.push(format!("read {name}: {error}")),
        }
    }
    let manifest = json!({
        "schema": "primefield-ic-kernel-incidence-system/v1",
        "protocol_id": PROTOCOL,
        "arm": arm,
        "p": p,
        "dimension": source[0].len(),
        "rank": source[0].len() - 4,
        "chart": 0,
        "variables": variables,
        "equations": equations,
        "source_pencil_sha256": source_digest,
        "transformed_pencil_sha256": transformed_digest,
        "system_sha256": system_digest,
        "ground_truth_embedded": false
    });
    match read_json(&producer_directory.join("manifest.json")) {
        Ok(actual) if actual == manifest => {}
        Ok(_) => {
            errors.push("producer manifest differs from independent reconstruction".to_owned())
        }
        Err(error) => errors.push(error),
    }
    let expected_extraction = extraction_from_path(arm, solver_output);
    match read_json(extraction_path) {
        Ok(actual) if actual == expected_extraction => {}
        Ok(_) => errors.push("extraction differs from independent parser/replay".to_owned()),
        Err(error) => errors.push(error),
    }
    let expected_counters = match fs::read_to_string(solver_log) {
        Ok(log) => match counter_report(arm, &log) {
            Ok(report) => report,
            Err(error) => {
                errors.push(error);
                Value::Null
            }
        },
        Err(error) => {
            errors.push(format!("read solver log: {error}"));
            Value::Null
        }
    };
    match read_json(counters_path) {
        Ok(actual) if actual == expected_counters => {}
        Ok(_) => errors.push("solver counters differ from independent log parse".to_owned()),
        Err(error) => errors.push(error),
    }
    let expected_census = census(arm);
    if !census_is_admissible(&expected_census) {
        errors.push("independent exhaustive census invalidates the experiment".to_owned());
    }
    if !completed_projection_matches_census(&expected_extraction, &expected_census) {
        errors.push(
            "completed solver projection differs from independent exhaustive graph census"
                .to_owned(),
        );
    }
    match read_json(census_path) {
        Ok(actual) if actual == expected_census => {}
        Ok(_) => errors.push("census differs from independent exhaustive recomputation".to_owned()),
        Err(error) => errors.push(error),
    }
    let decision = if errors.is_empty() {
        "AUDIT_PASS"
    } else {
        "AUDIT_REJECTED"
    };
    json!({
        "schema": "primefield-ic-kernel-incidence-audit/v1",
        "protocol_id": PROTOCOL,
        "arm": arm,
        "source_pencil_sha256": expected_source_digest,
        "transformed_pencil_sha256": transformed_digest,
        "system_sha256": system_digest,
        "extraction_decision": expected_extraction["decision"],
        "counter_decision": expected_counters["decision"],
        "census_decision": expected_census["decision"],
        "validation_errors": errors,
        "decision": decision
    })
}

fn audit_custody(path: &Path) -> Value {
    let mut errors = Vec::new();
    let bytes = match fs::read(path) {
        Ok(bytes) => bytes,
        Err(error) => {
            return json!({
                "schema": "primefield-ic-kernel-incidence-custody-audit/v1",
                "protocol_id": PROTOCOL,
                "validation_errors": [format!("read frozen inputs: {error}")],
                "decision": "AUDIT_REJECTED"
            });
        }
    };
    if bytes_digest(&bytes) != FROZEN_INPUTS_DIGEST {
        errors.push("frozen-input digest mismatch".to_owned());
    }
    match serde_json::from_slice::<Value>(&bytes) {
        Ok(value) => {
            let semantic_match = value["protocol_id"] == PROTOCOL
                && value["solver"]["source_commit"]
                    == "cc044551f8e202d00691990fd3fd0b1226a88ea2"
                && value["solver"]["threads"] == 1
                && value["cell"]["p"] == 31
                && value["cell"]["a"] == 5
                && value["cell"]["b"] == 10
                && value["cell"]["n"] == 5
                && value["cell"]["target"] == json!([5, 6])
                && value["cell"]["affine_pencil_sha256"] == CURVE_DIGEST
                && value["cell"]["random_pencil_sha256"] == RANDOM_DIGEST
                && value["toy"]["affine_coefficient_sha256"] == TOY_DIGEST
                && value["limits"]["wall_seconds_per_scientific_arm"] == 900
                && value["limits"]["process_tree_rss_bytes"] == 4_294_967_296_u64
                && value["limits"]["cloud_usd_total"] == 3.0
                && value["inherited_files"]
                    ["research/primefield_ic_fraction_free_schur_20261130/continuation-20261210/CONTROL_RESULT.json"]
                    == "461b95e9cff1a4958aa0ce1cd4ad8cc16caa8d93f7f5345b17a7aa87e83189a5";
            if !semantic_match {
                errors.push("frozen-input semantic contract mismatch".to_owned());
            }
        }
        Err(error) => errors.push(format!("parse frozen inputs: {error}")),
    }
    let decision = if errors.is_empty() {
        "AUDIT_PASS"
    } else {
        "AUDIT_REJECTED"
    };
    json!({
        "schema": "primefield-ic-kernel-incidence-custody-audit/v1",
        "protocol_id": PROTOCOL,
        "frozen_inputs_sha256": bytes_digest(&bytes),
        "validation_errors": errors,
        "decision": decision
    })
}

fn write_report(path: &Path, report: &Value) {
    let bytes = serde_json::to_vec_pretty(report).expect("report JSON");
    fs::write(path, &bytes).unwrap_or_else(|error| reject(&error.to_string()));
    println!("{}", String::from_utf8(bytes).expect("UTF-8 JSON"));
}

fn main() {
    let arguments: Vec<String> = env::args().collect();
    if arguments.len() == 5 && arguments[1] == "parse" {
        let report = extraction_from_path(&arguments[2], Path::new(&arguments[3]));
        let passed = report["decision"] == "COMPLETE";
        write_report(Path::new(&arguments[4]), &report);
        if !passed {
            std::process::exit(1);
        }
        return;
    }
    if arguments.len() == 10 && arguments[1] == "audit" {
        let report = audit_run(
            &arguments[2],
            Path::new(&arguments[3]),
            Path::new(&arguments[4]),
            Path::new(&arguments[5]),
            Path::new(&arguments[6]),
            Path::new(&arguments[7]),
            Path::new(&arguments[8]),
        );
        let passed = report["decision"] == "AUDIT_PASS";
        write_report(Path::new(&arguments[9]), &report);
        if !passed {
            std::process::exit(1);
        }
        return;
    }
    if arguments.len() == 4 && arguments[1] == "audit-custody" {
        let report = audit_custody(Path::new(&arguments[2]));
        let passed = report["decision"] == "AUDIT_PASS";
        write_report(Path::new(&arguments[3]), &report);
        if !passed {
            std::process::exit(1);
        }
        return;
    }
    if arguments.len() == 5 && arguments[1] == "counters" {
        let report = fs::read_to_string(&arguments[3])
            .map_err(|error| format!("read msolve log: {error}"))
            .and_then(|log| counter_report(&arguments[2], &log))
            .unwrap_or_else(|error| {
                json!({
                    "schema": "primefield-ic-kernel-incidence-msolve-counters/v1",
                    "protocol_id": PROTOCOL,
                    "arm": arguments[2],
                    "validation_errors": [error],
                    "decision": "COUNTERS_INCOMPLETE"
                })
            });
        let passed = report["decision"] == "COUNTERS_COMPLETE";
        write_report(Path::new(&arguments[4]), &report);
        if !passed {
            std::process::exit(1);
        }
        return;
    }
    if arguments.len() != 3 {
        reject(
            "usage: kernel-incidence-verifier <candidate|random|toy> <output.json> | parse <arm> <msolve.out> <output.json> | counters <arm> <msolve.log> <output.json> | audit <arm> <producer-dir> <msolve.out> <msolve.log> <counters.json> <extraction.json> <census.json> <output.json> | audit-custody <FROZEN_INPUTS.json> <output.json>",
        );
    }
    let report = census(&arguments[1]);
    let passed = report["decision"] == "CENSUS_PASS";
    write_report(Path::new(&arguments[2]), &report);
    if !passed {
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn completed_solver_projection_must_equal_census() {
        let census = json!({
            "decision": "CENSUS_PASS",
            "graph_members": [[1, 2, 3], [4, 5, 6]]
        });
        let exact = json!({
            "decision": "COMPLETE",
            "projected_triples": [[1, 2, 3], [4, 5, 6]]
        });
        let omitted = json!({
            "decision": "COMPLETE",
            "projected_triples": [[1, 2, 3]]
        });
        let incomplete = json!({"decision": "INCOMPLETE"});
        assert!(completed_projection_matches_census(&exact, &census));
        assert!(!completed_projection_matches_census(&omitted, &census));
        assert!(completed_projection_matches_census(&incomplete, &census));
    }

    #[test]
    fn invalid_or_lower_rank_census_is_not_admissible() {
        let valid = json!({
            "decision": "CENSUS_PASS",
            "rank_below_target": []
        });
        let invalid = json!({
            "decision": "INVALID_EXPERIMENT",
            "rank_below_target": [[1, 2, 3]]
        });
        let inconsistent = json!({
            "decision": "CENSUS_PASS",
            "rank_below_target": [[1, 2, 3]]
        });
        assert!(census_is_admissible(&valid));
        assert!(!census_is_admissible(&invalid));
        assert!(!census_is_admissible(&inconsistent));
    }

    #[test]
    fn rank_and_graph_predicate_on_synthetic_blocks() {
        let mut matrix = zero_matrix(6, 6);
        matrix[0][0] = 1;
        matrix[1][1] = 1;
        assert_eq!(rank(&matrix, 7), 2);
        assert!(graph_system_has_solution(&matrix, 2, 7));
        matrix[2][2] = 1;
        assert_eq!(rank(&matrix, 7), 3);
        assert!(!graph_system_has_solution(&matrix, 2, 7));
    }

    #[test]
    fn group_law_identity_and_inverse() {
        let point = Some((1, 4));
        assert_eq!(add_points(None, point), point);
        assert_eq!(add_points(point, Some((1, 27))), None);
    }

    #[test]
    fn chart_is_invertible_on_synthetic_dimensions() {
        assert_eq!(rank(&chart_matrix(7, 6, "left"), 7), 6);
        assert_eq!(rank(&chart_matrix(7, 6, "right"), 7), 6);
    }

    #[test]
    fn independent_toy_system_matches_frozen_preflight() {
        let source = toy_pencil();
        assert_eq!(canonical_digest(&source), TOY_DIGEST);
        let transformed = transform(&source, 7);
        let (system, variables, equations) = canonical_system(&transformed, 7);
        assert_eq!(variables, 11);
        assert_eq!(equations, 27);
        assert_eq!(
            bytes_digest(system.as_bytes()),
            "efa22d93ea8923760309955a8f2a9d8265cce1347783e5b8beee0448c9f654ae"
        );
    }
}

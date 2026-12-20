use hmac::{Hmac, Mac};
use serde_json::json;
use sha2::{Digest, Sha256};
use std::env;
use std::fs;
use std::path::Path;

type Matrix = Vec<Vec<u32>>;
type Pencil = Vec<Matrix>;
type HmacSha256 = Hmac<Sha256>;

const PROTOCOL: &str = "PRIMEFIELD-IC-KERNEL-INCIDENCE-019";
const MASTER_HEX: &str = "275c961d3a8402e44bfcec2dab92329f97366320798f022258b0f39aaa8e84dd";
const EXPECTED_CURVE: &str = "56c7b15db7128152625d94824c192711f9d2a0c09623f36b8dbab1f11d0bcc51";
const EXPECTED_RANDOM: &str = "a7fffc8e6832367a0b5d0907204e09bb46936a5e9efd09d42d532ebc228ce974";
const EXPECTED_TOY: &str = "eda59bce442c759641cb17a56b43875a9b272be11e475345f554ace451f36df1";

fn fail(message: &str) -> ! {
    eprintln!("kernel-incidence-producer: {message}");
    std::process::exit(2);
}

fn mod_pow(mut base: u32, mut exponent: u32, modulus: u32) -> u32 {
    let mut out = 1_u64;
    let mut power = u64::from(base % modulus);
    let m = u64::from(modulus);
    while exponent != 0 {
        if exponent & 1 == 1 {
            out = out * power % m;
        }
        power = power * power % m;
        exponent >>= 1;
    }
    base = (out % m) as u32;
    base
}

fn mod_inv(value: u32, modulus: u32) -> u32 {
    assert!(value != 0);
    mod_pow(value, modulus - 2, modulus)
}

fn matrix_rank(matrix: &Matrix, p: u32) -> usize {
    if matrix.is_empty() {
        return 0;
    }
    let mut work = matrix.clone();
    let mut row = 0;
    for column in 0..work[0].len() {
        let pivot = (row..work.len()).find(|&i| !work[i][column].is_multiple_of(p));
        let Some(pivot) = pivot else { continue };
        work.swap(row, pivot);
        let inverse = mod_inv(work[row][column] % p, p);
        for value in &mut work[row] {
            *value = ((*value as u64 * inverse as u64) % p as u64) as u32;
        }
        for i in 0..work.len() {
            if i == row || work[i][column] == 0 {
                continue;
            }
            let scale = work[i][column];
            for j in column..work[i].len() {
                work[i][j] =
                    (work[i][j] + p - ((scale as u64 * work[row][j] as u64) % p as u64) as u32) % p;
            }
        }
        row += 1;
        if row == work.len() {
            break;
        }
    }
    row
}

fn zeros(rows: usize, columns: usize) -> Matrix {
    vec![vec![0; columns]; rows]
}

fn identity(size: usize) -> Matrix {
    let mut out = zeros(size, size);
    for (i, row) in out.iter_mut().enumerate() {
        row[i] = 1;
    }
    out
}

fn matmul(left: &Matrix, right: &Matrix, p: u32) -> Matrix {
    assert!(!left.is_empty() && !right.is_empty());
    assert_eq!(left[0].len(), right.len());
    let mut out = zeros(left.len(), right[0].len());
    for (i, left_row) in left.iter().enumerate() {
        for (k, &entry) in left_row.iter().enumerate() {
            if entry == 0 {
                continue;
            }
            for (j, &other) in right[k].iter().enumerate() {
                out[i][j] = ((out[i][j] as u64 + entry as u64 * other as u64) % p as u64) as u32;
            }
        }
    }
    out
}

fn hmac_digest(message: &str) -> [u8; 32] {
    let master = hex::decode(MASTER_HEX).expect("valid master seed");
    let mut mac = HmacSha256::new_from_slice(&master).expect("HMAC key");
    mac.update(message.as_bytes());
    mac.finalize().into_bytes().into()
}

fn digest_mod(message: &str, modulus: usize) -> usize {
    hmac_digest(message).iter().fold(0_usize, |value, byte| {
        (value * 256 + usize::from(*byte)) % modulus
    })
}

fn chart_word_mod(
    p: u32,
    d: usize,
    chart: usize,
    side: &str,
    factor: &str,
    entry: usize,
    modulus: usize,
) -> usize {
    let message = format!(
        "primefield-ic-fraction-free-schur/chart/v1\0{p}/{d}/{chart}/{side}/{factor}/{entry}"
    );
    digest_mod(&message, modulus)
}

fn chart_preconditioner(p: u32, d: usize, chart: usize, side: &str) -> Matrix {
    assert!(chart < 16 && (side == "left" || side == "right"));
    let mut permutation: Vec<usize> = (0..d).collect();
    for (entry, end) in (1..d).rev().enumerate() {
        let choice = chart_word_mod(p, d, chart, side, "permutation", entry, end + 1);
        permutation.swap(end, choice);
    }
    let mut pi = zeros(d, d);
    for (row, column) in permutation.into_iter().enumerate() {
        pi[row][column] = 1;
    }
    let mut lower = identity(d);
    let mut upper = identity(d);
    for row in 0..d {
        for (column, entry) in lower[row].iter_mut().enumerate().take(row) {
            *entry =
                chart_word_mod(p, d, chart, side, "lower", row * d + column, p as usize) as u32;
        }
        for (column, entry) in upper[row].iter_mut().enumerate().skip(row + 1) {
            *entry =
                chart_word_mod(p, d, chart, side, "upper", row * d + column, p as usize) as u32;
        }
    }
    let out = matmul(&matmul(&pi, &lower, p), &upper, p);
    assert_eq!(matrix_rank(&out, p), d);
    out
}

fn polynomial_multiply(left: &[u32], right: &[u32], p: u32) -> Vec<u32> {
    let mut out = vec![0; left.len() + right.len() - 1];
    for (i, &u) in left.iter().enumerate() {
        for (j, &v) in right.iter().enumerate() {
            out[i + j] = ((out[i + j] as u64 + u as u64 * v as u64) % p as u64) as u32;
        }
    }
    out
}

fn factor_base_modulus(valid_x: &[u32], p: u32) -> Vec<u32> {
    let mut modulus = vec![1];
    for &x in valid_x {
        let mut out = vec![0; modulus.len() + 1];
        for (i, &value) in modulus.iter().enumerate() {
            out[i] = (out[i] + p - ((x as u64 * value as u64) % p as u64) as u32) % p;
            out[i + 1] = (out[i + 1] + value) % p;
        }
        modulus = out;
    }
    modulus
}

fn reduce_modulus(values: &[u32], modulus: &[u32], p: u32) -> Vec<u32> {
    let degree = modulus.len() - 1;
    let mut work: Vec<u32> = values.iter().map(|value| value % p).collect();
    while work.len() > degree {
        let leading = *work.last().expect("nonempty");
        let shift = work.len() - modulus.len();
        if leading != 0 {
            for (j, &value) in modulus.iter().enumerate() {
                work[shift + j] =
                    (work[shift + j] + p - ((leading as u64 * value as u64) % p as u64) as u32) % p;
            }
        }
        work.pop();
    }
    work.resize(degree, 0);
    work
}

fn multiplication_block(values: &[u32], modulus: &[u32], p: u32) -> Matrix {
    let degree = modulus.len() - 1;
    let columns: Vec<Vec<u32>> = (0..degree)
        .map(|column| {
            let mut shifted = vec![0; column];
            shifted.extend_from_slice(values);
            reduce_modulus(&shifted, modulus, p)
        })
        .collect();
    let mut matrix = zeros(degree, degree);
    for (row_index, row) in matrix.iter_mut().enumerate() {
        for (entry, column) in row.iter_mut().zip(&columns) {
            *entry = column[row_index];
        }
    }
    matrix
}

fn valid_x_values(p: u32, n: u32, a: u32, b: u32) -> Vec<u32> {
    (0..p)
        .filter(|&x| mod_pow(x, n, p) == 1)
        .filter(|&x| {
            let rhs = ((x as u64 * x as u64 % p as u64 * x as u64 + a as u64 * x as u64 + b as u64)
                % p as u64) as u32;
            rhs != 0 && mod_pow(rhs, (p - 1) / 2, p) == 1
        })
        .collect()
}

fn multiplication_matrix(triple: [u32; 3]) -> Matrix {
    let (p, a, b, n) = (31, 5, 10, 5);
    let target = (5_u32, 6_u32);
    let valid_x = valid_x_values(p, n, a, b);
    assert_eq!(valid_x.len(), 5);
    let [a1, a2, b0] = triple;
    let a0 = (target.1 * (target.0 + b0) + p - (a1 * target.0) % p + p
        - ((a2 as u64 * target.0 as u64 * target.0 as u64) % p as u64) as u32)
        % p;
    let poly_a = [a0, a1, a2];
    let poly_b = [b0, 1];
    let poly_bf = polynomial_multiply(&poly_b, &[b, a, 0, 1], p);
    let modulus = factor_base_modulus(&valid_x, p);
    let ma = multiplication_block(&poly_a, &modulus, p);
    let mb = multiplication_block(&poly_b, &modulus, p);
    let mbf = multiplication_block(&poly_bf, &modulus, p);
    let degree = valid_x.len();
    let mut out = Vec::with_capacity(2 * degree);
    for row in 0..degree {
        let mut joined = ma[row].clone();
        joined.extend_from_slice(&mbf[row]);
        out.push(joined);
    }
    for row in 0..degree {
        let mut joined = mb[row].clone();
        joined.extend_from_slice(&ma[row]);
        out.push(joined);
    }
    out
}

fn curve_pencil() -> Pencil {
    let zero = multiplication_matrix([0, 0, 0]);
    let mut coefficients = vec![zero.clone()];
    for triple in [[1, 0, 0], [0, 1, 0], [0, 0, 1]] {
        let value = multiplication_matrix(triple);
        let difference = value
            .iter()
            .zip(&zero)
            .map(|(row, base)| {
                row.iter()
                    .zip(base)
                    .map(|(&entry, &origin)| (entry + 31 - origin) % 31)
                    .collect()
            })
            .collect();
        coefficients.push(difference);
    }
    coefficients
}

fn random_nonzero(coefficient: usize, row: usize, column: usize) -> u32 {
    for retry in 0_usize.. {
        let message = format!(
            "primefield-ic-fraction-free-schur/random-pencil/v1\031/5/fresh/{coefficient}/{row}/{column}/retry/{retry}"
        );
        let value = digest_mod(&message, 31) as u32;
        if value != 0 {
            return value;
        }
    }
    unreachable!()
}

fn matched_random_pencil(coefficients: &Pencil) -> Pencil {
    coefficients
        .iter()
        .enumerate()
        .map(|(k, matrix)| {
            matrix
                .iter()
                .enumerate()
                .map(|(i, row)| {
                    row.iter()
                        .enumerate()
                        .map(|(j, &value)| {
                            if value == 0 {
                                0
                            } else {
                                random_nonzero(k, i, j)
                            }
                        })
                        .collect()
                })
                .collect()
        })
        .collect()
}

fn toy_value(component: &str, index: usize, retry: usize) -> u32 {
    let message = format!(
        "primefield-ic-fraction-free-schur/toy/v1\0toy-p7-d6-nullity4/{component}/{index}/retry/{retry}"
    );
    digest_mod(&message, 7) as u32
}

fn toy_matrix(component: &str, rows: usize, columns: usize, retry: usize) -> Matrix {
    (0..rows)
        .map(|i| {
            (0..columns)
                .map(|j| toy_value(component, i * columns + j, retry))
                .collect()
        })
        .collect()
}

fn toy_pencil() -> Pencil {
    let matrices: Vec<Matrix> = (1..=3)
        .map(|i| toy_matrix(&format!("M{i}"), 6, 6, 0))
        .collect();
    let planted = [
        toy_value("planted_t", 0, 0),
        toy_value("planted_t", 1, 0),
        toy_value("planted_t", 2, 0),
    ];
    let mut retry_x = 0;
    let x = loop {
        let candidate = toy_matrix("X", 6, 2, retry_x);
        if matrix_rank(&candidate, 7) == 2 {
            break candidate;
        }
        retry_x += 1;
    };
    let mut retry_y = 0;
    let y = loop {
        let candidate = toy_matrix("Y", 2, 6, retry_y);
        if matrix_rank(&candidate, 7) == 2 {
            break candidate;
        }
        retry_y += 1;
    };
    let planted_matrix = matmul(&x, &y, 7);
    let mut m0 = zeros(6, 6);
    for i in 0..6 {
        for j in 0..6 {
            let adjustment = (0..3)
                .map(|k| planted[k] as u64 * matrices[k][i][j] as u64)
                .sum::<u64>()
                % 7;
            m0[i][j] = (planted_matrix[i][j] + 7 - adjustment as u32) % 7;
        }
    }
    let mut out = vec![m0];
    out.extend(matrices);
    out
}

fn json_digest(value: &Pencil) -> String {
    let bytes = serde_json::to_vec(value).expect("serialize pencil");
    format!("{:x}", Sha256::digest(bytes))
}

fn transform_pencil(coefficients: &Pencil, p: u32) -> Pencil {
    let d = coefficients[0].len();
    let left = chart_preconditioner(p, d, 0, "left");
    let right = chart_preconditioner(p, d, 0, "right");
    coefficients
        .iter()
        .map(|matrix| matmul(&matmul(&left, matrix, p), &right, p))
        .collect()
}

fn add_term(terms: &mut Vec<String>, coefficient: u32, monomial: &str) {
    if coefficient == 0 {
        return;
    }
    if monomial.is_empty() {
        terms.push(coefficient.to_string());
    } else if coefficient == 1 {
        terms.push(monomial.to_owned());
    } else {
        terms.push(format!("{coefficient}*{monomial}"));
    }
}

fn emit_system(coefficients: &Pencil, p: u32) -> (String, usize, usize) {
    let d = coefficients[0].len();
    let r = d - 4;
    let mut variables = Vec::with_capacity(4 * r + 3);
    for row in 0..r {
        for column in 0..4 {
            variables.push(format!("z{row}_{column}"));
        }
    }
    variables.extend(["a1".to_owned(), "a2".to_owned(), "b0".to_owned()]);
    let parameter_names = ["", "a1", "a2", "b0"];
    let mut equations = Vec::with_capacity(4 * d + 3);
    for row in 0..d {
        for graph_column in 0..4 {
            let mut terms = Vec::new();
            for (source_column, _) in coefficients[0][row].iter().enumerate().take(r) {
                let z = format!("z{source_column}_{graph_column}");
                for k in 0..4 {
                    let monomial = if k == 0 {
                        z.clone()
                    } else {
                        format!("{}*{z}", parameter_names[k])
                    };
                    add_term(&mut terms, coefficients[k][row][source_column], &monomial);
                }
            }
            let source_column = r + graph_column;
            for k in 0..4 {
                add_term(
                    &mut terms,
                    coefficients[k][row][source_column],
                    parameter_names[k],
                );
            }
            equations.push(if terms.is_empty() {
                "0".to_owned()
            } else {
                terms.join("+")
            });
        }
    }
    equations.push(format!("a1^{p}+{}*a1", p - 1));
    equations.push(format!("a2^{p}+{}*a2", p - 1));
    equations.push(format!("b0^{p}+{}*b0", p - 1));
    let text = format!("{}\n{p}\n{}\n", variables.join(", "), equations.join(",\n"));
    (text, variables.len(), equations.len())
}

fn sha256_hex(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

fn main() {
    let arguments: Vec<String> = env::args().collect();
    if arguments.len() != 3 {
        fail("usage: kernel-incidence-producer <candidate|random|toy> <output-directory>");
    }
    let arm = arguments[1].as_str();
    let output_directory = Path::new(&arguments[2]);
    let (p, source, expected) = match arm {
        "candidate" => (31, curve_pencil(), EXPECTED_CURVE),
        "random" => {
            let curve = curve_pencil();
            (31, matched_random_pencil(&curve), EXPECTED_RANDOM)
        }
        "toy" => (7, toy_pencil(), EXPECTED_TOY),
        _ => fail("arm must be candidate, random, or toy"),
    };
    let source_digest = json_digest(&source);
    if source_digest != expected {
        fail(&format!(
            "source digest mismatch: expected {expected}, got {source_digest}"
        ));
    }
    let transformed = transform_pencil(&source, p);
    let transformed_digest = json_digest(&transformed);
    let (system, variables, equations) = emit_system(&transformed, p);
    let system_digest = sha256_hex(system.as_bytes());
    fs::create_dir_all(output_directory).unwrap_or_else(|error| fail(&error.to_string()));
    let source_bytes = serde_json::to_vec(&source).expect("source pencil JSON");
    let transformed_bytes = serde_json::to_vec(&transformed).expect("transformed pencil JSON");
    fs::write(output_directory.join("source-pencil.json"), &source_bytes)
        .unwrap_or_else(|error| fail(&error.to_string()));
    fs::write(
        output_directory.join("transformed-pencil.json"),
        &transformed_bytes,
    )
    .unwrap_or_else(|error| fail(&error.to_string()));
    fs::write(output_directory.join("system.ms"), system.as_bytes())
        .unwrap_or_else(|error| fail(&error.to_string()));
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
    let manifest_bytes = serde_json::to_vec_pretty(&manifest).expect("manifest JSON");
    fs::write(output_directory.join("manifest.json"), &manifest_bytes)
        .unwrap_or_else(|error| fail(&error.to_string()));
    println!("{}", String::from_utf8(manifest_bytes).expect("UTF-8 JSON"));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn modular_arithmetic() {
        assert_eq!(mod_pow(3, 30, 31), 1);
        assert_eq!(mod_inv(7, 31) * 7 % 31, 1);
    }

    #[test]
    fn chart_matrices_are_invertible() {
        assert_eq!(
            matrix_rank(&chart_preconditioner(31, 10, 0, "left"), 31),
            10
        );
        assert_eq!(
            matrix_rank(&chart_preconditioner(31, 10, 0, "right"), 31),
            10
        );
    }

    #[test]
    fn synthetic_graph_system_shape() {
        let mut pencil = vec![zeros(6, 6); 4];
        for (i, row) in pencil[0].iter_mut().enumerate().take(2) {
            row[i] = 1;
        }
        let (system, variables, equations) = emit_system(&pencil, 7);
        assert_eq!(variables, 11);
        assert_eq!(equations, 27);
        assert!(system.starts_with("z0_0, z0_1"));
        assert!(system.contains("a1^7+6*a1"));
    }
}

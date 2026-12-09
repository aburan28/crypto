//! Standalone verifier for `control-curve-audit.tsv`.
//!
//! Compile with `rustc`; this deliberately has no crate or candidate-source
//! dependency.  It recounts points from square-root multiplicities, checks the
//! complete trial-division factorization and enforces first-prime selection.

use std::collections::BTreeMap;
use std::fs;

const HEADER: &str = "field_modulus\tfield_bits\ta\tb\tdiscriminant\tcurve_order\tfactorization\trational_two_torsion_x\tselected";
const FIELDS: [u64; 5] = [31, 127, 8_191, 131_071, 524_287];

#[derive(Debug)]
struct Row {
    p: u64,
    bits: u32,
    a: u64,
    b: u64,
    discriminant: u64,
    order: Option<u64>,
    factorization: String,
    torsion_x: Vec<u64>,
    selected: bool,
}

fn main() {
    if let Err(error) = run() {
        eprintln!("control-curve audit failed: {error}");
        std::process::exit(1);
    }
}

fn run() -> Result<(), String> {
    let path = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "control-curve-audit.tsv".into());
    let input = fs::read_to_string(&path).map_err(|error| format!("read {path}: {error}"))?;
    let mut lines = input.lines();
    if lines.next() != Some(HEADER) {
        return Err("unexpected TSV header".into());
    }
    let rows = lines
        .enumerate()
        .map(|(index, line)| parse_row(index + 2, line))
        .collect::<Result<Vec<_>, _>>()?;
    let mut by_field = BTreeMap::<u64, Vec<&Row>>::new();
    for row in &rows {
        by_field.entry(row.p).or_default().push(row);
    }
    if by_field.keys().copied().collect::<Vec<_>>() != FIELDS {
        return Err("TSV fields differ from the frozen Mersenne roster".into());
    }

    let mut selected = Vec::new();
    for p in FIELDS {
        if !is_prime(p) || !(p + 1).is_power_of_two() {
            return Err(format!("{p} is not a Mersenne prime"));
        }
        let field_rows = &by_field[&p];
        let mut saw_selected = false;
        for (index, row) in field_rows.iter().enumerate() {
            if row.bits != (p + 1).trailing_zeros() || row.a != 1 || row.b != index as u64 + 1 {
                return Err(format!("F_{p} row {} violates scan order", row.b));
            }
            let discriminant = (4 * mod_pow(row.a, 3, p) + 27 * ((row.b * row.b) % p)) % p;
            if row.discriminant != discriminant {
                return Err(format!("F_{p} b={} discriminant mismatch", row.b));
            }
            if discriminant == 0 {
                if row.order.is_some()
                    || row.factorization != "-"
                    || !row.torsion_x.is_empty()
                    || row.selected
                {
                    return Err(format!("F_{p} b={} malformed singular row", row.b));
                }
                continue;
            }
            let (order, torsion_x) = count_points(p, row.a, row.b);
            if row.order != Some(order) || row.torsion_x != torsion_x {
                return Err(format!("F_{p} b={} point-count replay mismatch", row.b));
            }
            let factorization = factor_string(order);
            if row.factorization != factorization {
                return Err(format!("F_{p} b={} factorization mismatch", row.b));
            }
            let prime = is_prime(order);
            if row.selected != prime || saw_selected {
                return Err(format!("F_{p} b={} violates first-prime selection", row.b));
            }
            if row.selected {
                if !torsion_x.is_empty() || order % 2 == 0 {
                    return Err(format!("F_{p} selected curve has rational two-torsion"));
                }
                saw_selected = true;
                selected.push((p, row.b, order));
            }
        }
        if !saw_selected {
            return Err(format!("F_{p} has no selected row"));
        }
    }
    println!(
        "{{\"schema\":\"prime31.rcb-selector-control-curve-audit/v1\",\"rows\":{},\"selected\":{:?},\"candidate_solver_invocations\":0}}",
        rows.len(), selected
    );
    Ok(())
}

fn parse_row(line_number: usize, line: &str) -> Result<Row, String> {
    let fields = line.split('\t').collect::<Vec<_>>();
    if fields.len() != 9 {
        return Err(format!("line {line_number} has {} fields", fields.len()));
    }
    let number = |index: usize, label: &str| {
        fields[index]
            .parse::<u64>()
            .map_err(|_| format!("line {line_number} has invalid {label}"))
    };
    let order = if fields[5] == "singular" {
        None
    } else {
        Some(number(5, "curve order")?)
    };
    let torsion_x = if fields[7] == "-" {
        Vec::new()
    } else {
        fields[7]
            .split(',')
            .map(|value| {
                value
                    .parse::<u64>()
                    .map_err(|_| format!("line {line_number} has invalid torsion root"))
            })
            .collect::<Result<Vec<_>, _>>()?
    };
    let selected = match fields[8] {
        "true" => true,
        "false" => false,
        _ => return Err(format!("line {line_number} has invalid selected flag")),
    };
    Ok(Row {
        p: number(0, "field modulus")?,
        bits: number(1, "field bits")? as u32,
        a: number(2, "curve a")?,
        b: number(3, "curve b")?,
        discriminant: number(4, "discriminant")?,
        order,
        factorization: fields[6].into(),
        torsion_x,
        selected,
    })
}

fn count_points(p: u64, a: u64, b: u64) -> (u64, Vec<u64>) {
    let mut square_roots = vec![0u8; p as usize];
    for y in 0..p {
        square_roots[((y * y) % p) as usize] += 1;
    }
    let mut order = 1u64;
    let mut torsion_x = Vec::new();
    for x in 0..p {
        let rhs = (((x * x) % p * x) % p + (a * x) % p + b) % p;
        order += u64::from(square_roots[rhs as usize]);
        if rhs == 0 {
            torsion_x.push(x);
        }
    }
    (order, torsion_x)
}

fn factor_string(mut value: u64) -> String {
    let mut factors = Vec::new();
    let mut divisor = 2u64;
    while divisor <= value / divisor {
        let mut exponent = 0;
        while value % divisor == 0 {
            value /= divisor;
            exponent += 1;
        }
        if exponent != 0 {
            factors.push(if exponent == 1 {
                divisor.to_string()
            } else {
                format!("{divisor}^{exponent}")
            });
        }
        divisor = if divisor == 2 { 3 } else { divisor + 2 };
    }
    if value != 1 {
        factors.push(value.to_string());
    }
    factors.join("*")
}

fn is_prime(value: u64) -> bool {
    if value < 2 || value % 2 == 0 {
        return value == 2;
    }
    let mut divisor = 3u64;
    while divisor <= value / divisor {
        if value % divisor == 0 {
            return false;
        }
        divisor += 2;
    }
    true
}

fn mod_pow(mut base: u64, mut exponent: u64, modulus: u64) -> u64 {
    let mut result = 1u64;
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = ((result as u128 * base as u128) % modulus as u128) as u64;
        }
        base = ((base as u128 * base as u128) % modulus as u128) as u64;
        exponent >>= 1;
    }
    result
}

use std::env;
use std::fs;

fn field<'a>(line: &'a str, key: &str) -> Result<&'a str, String> {
    line.split_whitespace()
        .find_map(|part| part.strip_prefix(&format!("{key}=")))
        .ok_or_else(|| format!("missing {key}"))
}

fn number(line: &str, key: &str) -> Result<u128, String> {
    field(line, key)?
        .parse()
        .map_err(|_| format!("invalid {key}"))
}

fn rank_mod(mut matrix: Vec<Vec<u64>>, modulus: u64) -> usize {
    let rows = matrix.len();
    let cols = matrix[0].len();
    let mut pivot_row = 0;
    for col in 0..cols {
        let Some(pivot) = (pivot_row..rows).find(|&row| matrix[row][col] != 0) else {
            continue;
        };
        matrix.swap(pivot_row, pivot);
        let inverse = pow_mod(matrix[pivot_row][col], modulus - 2, modulus);
        for entry in &mut matrix[pivot_row][col..] {
            *entry = mul_mod(*entry, inverse, modulus);
        }
        let pivot_tail = matrix[pivot_row][col..].to_vec();
        for (row, values) in matrix.iter_mut().enumerate() {
            if row == pivot_row || values[col] == 0 {
                continue;
            }
            let factor = values[col];
            for (entry, &base) in values[col..].iter_mut().zip(&pivot_tail) {
                *entry = (*entry + modulus - mul_mod(factor, base, modulus)) % modulus;
            }
        }
        pivot_row += 1;
    }
    pivot_row
}

fn mul_mod(a: u64, b: u64, modulus: u64) -> u64 {
    ((a as u128 * b as u128) % modulus as u128) as u64
}

fn pow_mod(mut base: u64, mut exponent: u64, modulus: u64) -> u64 {
    let mut out = 1;
    while exponent != 0 {
        if exponent & 1 == 1 {
            out = mul_mod(out, base, modulus);
        }
        base = mul_mod(base, base, modulus);
        exponent >>= 1;
    }
    out
}

fn parse_row(text: &str, key: &str) -> Result<Vec<u64>, String> {
    field(text, key)?
        .split(',')
        .map(|value| value.parse().map_err(|_| format!("invalid {key}")))
        .collect()
}

fn main() -> Result<(), String> {
    let path = env::args()
        .nth(1)
        .ok_or_else(|| "usage: packing-obstruction-verify TRANSCRIPT".to_owned())?;
    let input = fs::read_to_string(path).map_err(|error| error.to_string())?;
    let matrix_line = input
        .lines()
        .find(|line| line.starts_with("LEFT_UNIT_MATRIX "))
        .ok_or_else(|| "missing left-unit matrix".to_owned())?;
    let matrix = (0..4)
        .map(|row| parse_row(matrix_line, &format!("row{row}")))
        .collect::<Result<Vec<_>, _>>()?;
    if matrix.iter().any(|row| row.len() != 4) {
        return Err("matrix is not four by four".to_owned());
    }
    for prime in [7u64, 31, 2_147_483_647] {
        if rank_mod(matrix.clone(), prime) != 4 {
            return Err(format!("left-unit rank is not four modulo {prime}"));
        }
    }
    if number(matrix_line, "rank")? != 4 {
        return Err("declared rank mismatch".to_owned());
    }
    let mut rows = 0u32;
    for line in input.lines().filter(|line| line.starts_with("ROW ")) {
        let depth = number(line, "depth")? as u32;
        let expected = 1u128 << (2 * depth);
        if number(line, "exact_state_lower")? != expected
            || number(line, "exact_work_lower")? != expected
        {
            return Err(format!("base-four recurrence mismatch at depth {depth}"));
        }
        rows += 1;
    }
    if rows != 17 {
        return Err(format!("expected 17 rows, found {rows}"));
    }
    let verdict = input
        .lines()
        .find(|line| line.starts_with("VERDICT "))
        .ok_or_else(|| "missing verdict".to_owned())?;
    if field(verdict, "label")? != "PACKED_TRANSFER_BASE4_STOP"
        || field(verdict, "algorithm_pass")? != "0"
        || field(verdict, "m7_admitted")? != "0"
    {
        return Err("verdict mismatch".to_owned());
    }
    println!("VERIFY schema=pplus-s5-packing-obstruction-v1 rows={rows} primes=7,31,2147483647 left_unit_rank=4 recurrences=exact verdict=ACCEPT");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::rank_mod;

    #[test]
    fn identity_has_rank_four() {
        let identity = (0..4)
            .map(|row| (0..4).map(|col| u64::from(row == col)).collect())
            .collect();
        assert_eq!(rank_mod(identity, 2_147_483_647), 4);
    }

    #[test]
    fn rank_three_corruption_is_detected() {
        let mut identity: Vec<Vec<u64>> = (0..4)
            .map(|row| (0..4).map(|col| u64::from(row == col)).collect())
            .collect();
        identity[3] = identity[2].clone();
        assert_eq!(rank_mod(identity, 31), 3);
    }
}

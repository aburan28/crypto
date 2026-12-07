//! Independent strict verifier for the invariant-slot transcript.
//!
//! Unlike the producer, this binary derives the count both by the recurrence
//! `U(k+1)=U(k)+k+1` and by streaming `i<=j` index tests. It retains no pair.

use std::fs::{self, OpenOptions};
use std::io::Write as _;

const SIZES: [u128; 9] = [1, 2, 4, 8, 16, 32, 64, 128, 256];
const HEADERS: [&str; 11] = [
    "schema=pplus-s5-invariant-norm-certificate/v1",
    "object=swap_invariants_of_A_tensor_A",
    "method=closed_form_without_pair_enumeration",
    "seed_manifest=null",
    "zkp=0",
    "target_processes=0",
    "pair_tensor_materialized=0",
    "root_grid_materialized=0",
    "s3_oracle=0",
    "cross_target_cache=0",
    "columns=n\tordered_slots\tdiagonal_slots\toff_diagonal_slots\tinvariant_slots\tu_2n_slots\tfour_u_minus_u_2n\tratio_numerator\tratio_denominator\tn_squared\ttwo_invariant_slots\ttwo_n_squared",
];

fn recurrence_count(n: u128) -> Result<u128, String> {
    let mut total = 0u128;
    for k in 1..=n {
        total = total
            .checked_add(k)
            .ok_or_else(|| "recurrence overflow".to_string())?;
    }
    Ok(total)
}

fn streamed_counts(n: u128) -> Result<(u128, u128, u128), String> {
    let mut ordered = 0u128;
    for _i in 0..n {
        for _j in 0..n {
            ordered = ordered
                .checked_add(1)
                .ok_or_else(|| "ordered stream overflow".to_string())?;
        }
    }
    let mut invariant = 0u128;
    let mut off_diagonal = 0u128;
    for i in 0..n {
        for j in i..n {
            invariant = invariant
                .checked_add(1)
                .ok_or_else(|| "invariant stream overflow".to_string())?;
            if i != j {
                off_diagonal = off_diagonal
                    .checked_add(1)
                    .ok_or_else(|| "off-diagonal stream overflow".to_string())?;
            }
        }
    }
    Ok((ordered, invariant, off_diagonal))
}

fn parse_row(line: &str) -> Result<[u128; 12], String> {
    let fields: Vec<&str> = line.split('\t').collect();
    if fields.len() != 12 {
        return Err(format!("row has {} fields, expected 12", fields.len()));
    }
    let mut parsed = [0u128; 12];
    for (index, field) in fields.iter().enumerate() {
        parsed[index] = field
            .parse::<u128>()
            .map_err(|_| format!("field {index} is not canonical u128: {field:?}"))?;
        if parsed[index].to_string() != *field {
            return Err(format!(
                "field {index} has noncanonical spelling: {field:?}"
            ));
        }
    }
    Ok(parsed)
}

fn verify(input: &str) -> Result<(), String> {
    if !input.ends_with('\n') {
        return Err("transcript lacks final newline".to_string());
    }
    let mut lines = input.lines();
    for expected in HEADERS {
        let actual = lines
            .next()
            .ok_or_else(|| format!("missing header {expected:?}"))?;
        if actual != expected {
            return Err(format!(
                "header mismatch: expected {expected:?}, got {actual:?}"
            ));
        }
    }
    for expected_n in SIZES {
        let line = lines
            .next()
            .ok_or_else(|| format!("missing row for n={expected_n}"))?;
        let row = parse_row(line)?;
        if row[0] != expected_n {
            return Err(format!(
                "size mismatch: expected {expected_n}, got {}",
                row[0]
            ));
        }
        let (ordered, streamed_u, off_diagonal) = streamed_counts(expected_n)?;
        let recurrence_u = recurrence_count(expected_n)?;
        let doubled_u = recurrence_count(
            expected_n
                .checked_mul(2)
                .ok_or_else(|| "doubled n overflow".to_string())?,
        )?;
        let four_u = recurrence_u
            .checked_mul(4)
            .ok_or_else(|| "four-U overflow".to_string())?;
        let gap = four_u
            .checked_sub(doubled_u)
            .ok_or_else(|| "negative gap".to_string())?;
        let twice_u = recurrence_u
            .checked_mul(2)
            .ok_or_else(|| "two-U overflow".to_string())?;
        let twice_n_squared = ordered
            .checked_mul(2)
            .ok_or_else(|| "two-n-squared overflow".to_string())?;
        let expected = [
            expected_n,
            ordered,
            expected_n,
            off_diagonal,
            recurrence_u,
            doubled_u,
            gap,
            doubled_u,
            recurrence_u,
            ordered,
            twice_u,
            twice_n_squared,
        ];
        if row != expected {
            return Err(format!(
                "row mismatch for n={expected_n}: {row:?} != {expected:?}"
            ));
        }
        if streamed_u != recurrence_u {
            return Err(format!("stream/recurrence disagreement for n={expected_n}"));
        }
        if gap != expected_n || ordered > twice_u || twice_u > twice_n_squared {
            return Err(format!(
                "asymptotic identity or sandwich failed for n={expected_n}"
            ));
        }
    }
    match lines.next() {
        Some("result=STRUCTURAL_COUNTS_EMITTED") => {}
        other => return Err(format!("missing result line: {other:?}")),
    }
    if let Some(extra) = lines.next() {
        return Err(format!("unexpected trailing line: {extra:?}"));
    }
    Ok(())
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [path, output_path] = args.as_slice() else {
        eprintln!("usage: invariant_norm_verifier TRANSCRIPT OUTPUT.txt");
        std::process::exit(2);
    };
    let input = match fs::read_to_string(path) {
        Ok(value) => value,
        Err(error) => {
            eprintln!("read error: {error}");
            std::process::exit(1);
        }
    };
    if let Err(error) = verify(&input) {
        eprintln!("verification rejected: {error}");
        std::process::exit(1);
    }
    let receipt = format!(
        "schema=pplus-s5-invariant-norm-verification/v1\n\
rows={}\n\
recurrence_match=1\n\
streamed_index_match=1\n\
doubling_identity_match=1\n\
quadratic_sandwich_match=1\n\
pair_state_retained=0\n\
class_a_b_gate=EXPLICIT_INVARIANT_NORM_THETA2_STOP\n",
        SIZES.len()
    );
    let mut output = match OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output_path)
    {
        Ok(output) => output,
        Err(error) => {
            eprintln!("output create error: {error}");
            std::process::exit(1);
        }
    };
    if let Err(error) = output.write_all(receipt.as_bytes()) {
        eprintln!("output write error: {error}");
        std::process::exit(1);
    }
    println!("verified={path}");
    println!("output={output_path}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn independent_counts_match_small_controls() {
        assert_eq!(recurrence_count(1).unwrap(), 1);
        assert_eq!(recurrence_count(2).unwrap(), 3);
        assert_eq!(recurrence_count(4).unwrap(), 10);
        assert_eq!(streamed_counts(4).unwrap(), (16, 10, 6));
    }

    #[test]
    fn malformed_row_is_rejected() {
        assert!(parse_row("1\t1").is_err());
        assert!(parse_row("01\t1\t1\t0\t1\t3\t1\t3\t1\t1\t2\t2").is_err());
    }
}

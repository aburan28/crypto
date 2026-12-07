//! Deterministic producer for the explicit symmetric-invariant slot count.
//!
//! This binary emits structural counts only. It does not construct a Dickson
//! root, a Semaev value, an ordered/unordered pair list, or a target query.

use std::fmt::Write as _;
use std::fs::OpenOptions;
use std::io::Write as IoWrite;

const SIZES: [u128; 9] = [1, 2, 4, 8, 16, 32, 64, 128, 256];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Counts {
    ordered: u128,
    diagonal: u128,
    off_diagonal: u128,
    invariant: u128,
    doubled_invariant: u128,
    gap_from_four: u128,
    n_squared: u128,
    twice_invariant: u128,
    twice_n_squared: u128,
}

fn counts(n: u128) -> Result<Counts, &'static str> {
    if n == 0 {
        return Err("frozen ladder excludes n=0");
    }
    let ordered = n.checked_mul(n).ok_or("ordered count overflow")?;
    let diagonal = n;
    let off_diagonal = n
        .checked_mul(n.checked_sub(1).ok_or("off-diagonal underflow")?)
        .ok_or("off-diagonal product overflow")?
        / 2;
    let invariant = diagonal
        .checked_add(off_diagonal)
        .ok_or("invariant count overflow")?;
    let two_n = n.checked_mul(2).ok_or("doubled n overflow")?;
    let doubled_invariant = two_n
        .checked_mul(two_n.checked_add(1).ok_or("doubled successor overflow")?)
        .ok_or("doubled invariant product overflow")?
        / 2;
    let four_invariant = invariant.checked_mul(4).ok_or("four-U overflow")?;
    let gap_from_four = four_invariant
        .checked_sub(doubled_invariant)
        .ok_or("negative four-U gap")?;
    let twice_invariant = invariant.checked_mul(2).ok_or("two-U overflow")?;
    let twice_n_squared = ordered.checked_mul(2).ok_or("two-n-squared overflow")?;
    Ok(Counts {
        ordered,
        diagonal,
        off_diagonal,
        invariant,
        doubled_invariant,
        gap_from_four,
        n_squared: ordered,
        twice_invariant,
        twice_n_squared,
    })
}

fn transcript() -> Result<String, &'static str> {
    let mut out = String::new();
    writeln!(out, "schema=pplus-s5-invariant-norm-certificate/v1").unwrap();
    writeln!(out, "object=swap_invariants_of_A_tensor_A").unwrap();
    writeln!(out, "method=closed_form_without_pair_enumeration").unwrap();
    writeln!(out, "seed_manifest=null").unwrap();
    writeln!(out, "zkp=0").unwrap();
    writeln!(out, "target_processes=0").unwrap();
    writeln!(out, "pair_tensor_materialized=0").unwrap();
    writeln!(out, "root_grid_materialized=0").unwrap();
    writeln!(out, "s3_oracle=0").unwrap();
    writeln!(out, "cross_target_cache=0").unwrap();
    writeln!(
        out,
        "columns=n\tordered_slots\tdiagonal_slots\toff_diagonal_slots\tinvariant_slots\tu_2n_slots\tfour_u_minus_u_2n\tratio_numerator\tratio_denominator\tn_squared\ttwo_invariant_slots\ttwo_n_squared"
    )
    .unwrap();
    for n in SIZES {
        let c = counts(n)?;
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            n,
            c.ordered,
            c.diagonal,
            c.off_diagonal,
            c.invariant,
            c.doubled_invariant,
            c.gap_from_four,
            c.doubled_invariant,
            c.invariant,
            c.n_squared,
            c.twice_invariant,
            c.twice_n_squared
        )
        .unwrap();
    }
    writeln!(out, "result=STRUCTURAL_COUNTS_EMITTED").unwrap();
    Ok(out)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [output_path] = args.as_slice() else {
        eprintln!("usage: invariant_norm_producer OUTPUT.tsv");
        std::process::exit(2);
    };
    let value = match transcript() {
        Ok(value) => value,
        Err(error) => {
            eprintln!("producer error: {error}");
            std::process::exit(1);
        }
    };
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
    if let Err(error) = output.write_all(value.as_bytes()) {
        eprintln!("output write error: {error}");
        std::process::exit(1);
    }
    println!("schema=pplus-s5-invariant-norm-producer-run/v1");
    println!("rows={}", SIZES.len());
    println!("output={output_path}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn recorded_small_counts_are_reproduced() {
        assert_eq!(counts(1).unwrap().invariant, 1);
        assert_eq!(counts(2).unwrap().invariant, 3);
        assert_eq!(counts(4).unwrap().invariant, 10);
    }

    #[test]
    fn doubling_gap_is_exact_on_frozen_ladder() {
        for n in SIZES {
            let c = counts(n).unwrap();
            assert_eq!(c.gap_from_four, n);
            assert!(c.n_squared <= c.twice_invariant);
            assert!(c.twice_invariant <= c.twice_n_squared);
        }
    }

    #[test]
    fn transcript_forbids_hidden_pair_state() {
        let value = transcript().unwrap();
        for marker in [
            "pair_tensor_materialized=0",
            "root_grid_materialized=0",
            "s3_oracle=0",
            "cross_target_cache=0",
        ] {
            assert!(value.contains(marker));
        }
    }
}

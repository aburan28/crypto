//! Per-matrix quotient-F4 telemetry exporter.
//!
//! `solve_command`'s `producer_json` records only `"matrices": len()`, so the
//! per-matrix `f4::MatrixStat` fields (columns, product rows, input nonzeros,
//! peak elimination nonzeros) are computed and then discarded by every other
//! entry point. This binary exports them.
//!
//! Scope: exact deterministic counts only. Wall time and RSS are NOT measured
//! and are not emitted; a matched runtime/memory comparison is a separate
//! isolated measurement and must not be derived from this output. The counts
//! are not a performance result, not a speedup and say nothing about ECDLP
//! cost. Producer-local development output.
//!
//! The pinned producer path (`src/main.rs`, `src/solve_command.rs`) is left
//! byte-identical; this is an additional read-only entry point.

use m31_projective_preclosure::f4;
use m31_projective_preclosure::systems::{self, Arm, WitnessMode};
use m31_projective_preclosure::{Poly, Ring};
use std::{env, process};

/// Mirrors `solve_command::presentation`: the quotient presentation is used
/// for the geometric tree arms, and the plain ring for monolithic/Fp2.
fn presentation(model: &systems::System) -> Result<(Ring, Vec<Poly>), String> {
    if model.arm != Arm::Monolithic && model.witness_mode == WitnessMode::Geometric {
        let (ring, equations, _names) = model.quotient_presentation().map_err(|e| e.to_string())?;
        Ok((ring, equations))
    } else {
        Ok((
            Ring::new(0, model.variables.len()).map_err(|e| e.to_string())?,
            model.equations.clone(),
        ))
    }
}

/// The budget `solve_command::producer_limits` uses, reproduced so this tool
/// reports the shipped development profile without importing a private item.
fn development_limits() -> f4::Limits {
    f4::Limits {
        max_pairs: 2_000,
        max_rows: 512,
        max_columns: 512,
        max_nonzeros: 25_000,
        max_basis: 64,
        max_degree: 8,
        max_steps: 32,
        max_reductions: 20_000,
    }
}

fn arm_of(name: &str) -> Result<Arm, String> {
    match name {
        "monolithic" => Ok(Arm::Monolithic),
        "preclosed_sequential" => Ok(Arm::PreclosedSequential),
        "preclosed_balanced" => Ok(Arm::PreclosedBalanced),
        "multiplicity_balanced" => Ok(Arm::MultiplicityBalanced),
        other => Err(format!("unknown arm {other}")),
    }
}

fn option<'a>(args: &'a [String], key: &str) -> Option<&'a str> {
    args.windows(2).find(|x| x[0] == key).map(|x| x[1].as_str())
}

fn escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

fn matrix_json(m: &f4::MatrixStat) -> String {
    format!(
        "{{\"pair_degree\":{},\"selected_pairs\":{},\"product_rows\":{},\"zero_rows\":{},\
\"reducer_rows\":{},\"columns\":{},\"input_nonzeros\":{},\"peak_elimination_nonzeros\":{},\
\"max_raw_product_degree\":{},\"max_post_nf_column_degree\":{},\"new_basis_polynomials\":{},\
\"field_multiplications\":{},\"completed\":{}}}",
        m.pair_degree,
        m.selected_pairs,
        m.product_rows,
        m.zero_rows,
        m.reducer_rows,
        m.columns,
        m.input_nonzeros,
        m.peak_elimination_nonzeros,
        m.max_raw_product_degree,
        m.max_post_nf_column_degree,
        m.new_basis_polynomials,
        m.field_multiplications,
        m.completed
    )
}

fn run(args: &[String]) -> Result<String, String> {
    let summands: usize = option(args, "--summands")
        .ok_or("missing --summands")?
        .parse()
        .map_err(|_| "invalid --summands")?;
    let case: usize = option(args, "--case")
        .unwrap_or("0")
        .parse()
        .map_err(|_| "invalid --case")?;
    let arm = arm_of(option(args, "--arm").ok_or("missing --arm")?)?;

    let plane = systems::fixture_plane(summands, case)?;
    let model = systems::build(&plane, arm, WitnessMode::Geometric).map_err(|e| e.to_string())?;
    let (ring, inputs) = presentation(&model)?;
    let limits = development_limits();
    let report = f4::compute(&ring, &inputs, limits).map_err(|e| e.to_string())?;

    let (status, reason) = match &report.status {
        f4::Status::Complete => ("complete", "null".to_string()),
        f4::Status::Incomplete { reason } => ("incomplete", format!("\"{}\"", escape(reason))),
    };
    let matrices = report
        .matrices
        .iter()
        .map(matrix_json)
        .collect::<Vec<_>>()
        .join(",");
    let s = &report.statistics;
    Ok(format!(
        "{{\"schema\":\"m31-quotient-f4-matrix-telemetry/v1\",\"field\":{},\"summands\":{},\
\"case\":{},\"arm\":\"{}\",\"mode\":\"geometric\",\"fixture_seed\":{},\"fixture_family\":\"{}\",\
\"budget_profile\":\"m3-development-v1\",\"status\":\"{}\",\"reason\":{},\"matrix_count\":{},\
\"matrices\":[{}],\"totals\":{{\"scheduled_pairs\":{},\"processed_pairs\":{},\"pending_pairs\":{},\
\"polynomial_reductions\":{},\"max_raw_product_degree\":{},\"max_post_nf_matrix_degree\":{},\
\"field_multiplications\":{}}},\"timing_and_rss\":\"not-measured\",\
\"standing\":\"producer-local-development-output\"}}",
        m31_projective_preclosure::M31,
        summands,
        case,
        arm.name(),
        plane.seed,
        escape(&plane.family),
        status,
        reason,
        report.matrices.len(),
        matrices,
        s.scheduled_pairs,
        s.processed_pairs,
        s.pending_pairs,
        s.polynomial_reductions,
        s.max_raw_product_degree,
        s.max_post_nf_matrix_degree,
        s.field_multiplications
    ))
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() || args.iter().any(|a| a == "--help" || a == "-h") {
        println!(
            "Usage: matrix_telemetry --summands 3 --arm preclosed_sequential [--case 0]\n\
             Exports per-matrix quotient-F4 counts as JSON on stdout.\n\
             Arms: monolithic, preclosed_sequential, preclosed_balanced, multiplicity_balanced.\n\
             Exact counts only; wall time and RSS are not measured."
        );
        return;
    }
    match run(&args) {
        Ok(json) => println!("{json}"),
        Err(e) => {
            eprintln!("matrix_telemetry: {e}");
            process::exit(2);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn stats(summands: usize, arm: Arm) -> f4::Report {
        let plane = systems::fixture_plane(summands, 0).unwrap();
        let model = systems::build(&plane, arm, WitnessMode::Geometric).unwrap();
        let (ring, inputs) = presentation(&model).unwrap();
        f4::compute(&ring, &inputs, development_limits()).unwrap()
    }

    /// Pins the one completing case the component's REPORT.md describes, so a
    /// change to what this path counts cannot pass unnoticed.
    #[test]
    fn m3_sequential_matches_reported_run() {
        let r = stats(3, Arm::PreclosedSequential);
        assert!(matches!(r.status, f4::Status::Complete));
        assert_eq!(r.matrices.len(), 10);
        assert_eq!(r.statistics.processed_pairs, 561);
        assert_eq!(r.statistics.max_raw_product_degree, 6);
        let rows: usize = r.matrices.iter().map(|m| m.product_rows).sum();
        let cols = r.matrices.iter().map(|m| m.columns).max().unwrap();
        let nnz: usize = r.matrices.iter().map(|m| m.input_nonzeros).sum();
        assert_eq!((rows, cols, nnz), (1725, 294, 10746));
    }

    /// Every exported matrix carries the fields the other paths discard.
    #[test]
    fn exported_matrices_are_nonempty_and_serialized() {
        let r = stats(3, Arm::MultiplicityBalanced);
        assert_eq!(r.matrices.len(), 9);
        for m in &r.matrices {
            assert!(m.columns > 0 && m.product_rows > 0);
            let json = matrix_json(m);
            assert!(json.contains("\"columns\":") && json.contains("\"input_nonzeros\":"));
        }
    }

    /// The development budget stops rather than reporting an oversized matrix:
    /// m=4 multiplicity_balanced reaches the 512-column cap exactly.
    #[test]
    fn column_cap_stops_the_run_instead_of_reporting_past_it() {
        let r = stats(4, Arm::MultiplicityBalanced);
        assert!(matches!(r.status, f4::Status::Incomplete { .. }));
        let cols = r.matrices.iter().map(|m| m.columns).max().unwrap();
        assert_eq!(cols, development_limits().max_columns);
    }

    /// Arity is bounded by the implemented Semaev polynomials (S_3..S_6 with
    /// the target included), so six summands is rejected, not merely absent.
    #[test]
    fn six_summands_is_rejected() {
        assert!(systems::fixture_plane(6, 0).is_err());
        assert!(systems::fixture_plane(2, 0).is_err());
        assert!(systems::fixture_plane(5, 0).is_ok());
    }
}

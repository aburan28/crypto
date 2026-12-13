use prime31_rcb_selector_source::census::{
    run_prime31_static_census_summary, run_small_static_census, run_small_static_census_summary,
};
use prime31_rcb_selector_source::controls::{dry_run_native_controls, full_native_controls};
use prime31_rcb_selector_source::experiment::{
    run_arithmetic_dag_smoke, run_elimination_smoke, run_factor_graph_smoke,
    run_static_b4_sequential, run_structural_width_development, run_structural_width_holdout,
};
use prime31_rcb_selector_source::formula::PinnedFormulae;
use prime31_rcb_selector_source::topology::{topology_manifest, topology_manifest_sha256};

fn main() {
    if let Err(error) = run() {
        eprintln!("error: {error}");
        std::process::exit(1);
    }
}

fn run() -> Result<(), String> {
    let command = std::env::args()
        .nth(1)
        .ok_or("usage: prime31-rcb-selector-source <verify-pins|emit-topologies|dry-run-native|full-native-controls|static-b4-sequential|static-topology-census-small|static-topology-census-small-summary|static-topology-census-prime31-summary|factor-graph-smoke|arithmetic-dag-smoke|elimination-smoke|structural-width-development FIELD_BITS|structural-width-holdout FIELD_BITS>")?;
    match command.as_str() {
        "verify-pins" => {
            let formulae = PinnedFormulae::load()?;
            println!(
                "{{\"mixed\":\"{}\",\"full\":\"{}\",\"topology_manifest_sha256\":\"{}\",\"candidate_solver_invocations\":0}}",
                formulae.mixed.program_sha256,
                formulae.full.program_sha256,
                topology_manifest_sha256()
            );
        }
        "emit-topologies" => print!("{}", topology_manifest()),
        "dry-run-native" => {
            println!(
                "{}",
                serde_json::to_string_pretty(&dry_run_native_controls()?)
                    .map_err(|error| error.to_string())?
            );
        }
        "full-native-controls" => {
            println!(
                "{}",
                serde_json::to_string_pretty(&full_native_controls()?)
                    .map_err(|error| error.to_string())?
            );
        }
        "static-b4-sequential" => {
            println!(
                "{}",
                serde_json::to_string_pretty(&run_static_b4_sequential()?)
                    .map_err(|error| error.to_string())?
            );
        }
        "static-topology-census-small" => {
            println!(
                "{}",
                serde_json::to_string_pretty(&run_small_static_census()?)
                    .map_err(|error| error.to_string())?
            );
        }
        "static-topology-census-small-summary" => {
            println!(
                "{}",
                serde_json::to_string_pretty(&run_small_static_census_summary()?)
                    .map_err(|error| error.to_string())?
            );
        }
        "static-topology-census-prime31-summary" => {
            println!(
                "{}",
                serde_json::to_string_pretty(&run_prime31_static_census_summary()?)
                    .map_err(|error| error.to_string())?
            );
        }
        "factor-graph-smoke" => {
            println!(
                "{}",
                serde_json::to_string_pretty(&run_factor_graph_smoke()?)
                    .map_err(|error| error.to_string())?
            );
        }
        "arithmetic-dag-smoke" => {
            println!(
                "{}",
                serde_json::to_string_pretty(&run_arithmetic_dag_smoke()?)
                    .map_err(|error| error.to_string())?
            );
        }
        "elimination-smoke" => {
            println!(
                "{}",
                serde_json::to_string_pretty(&run_elimination_smoke()?)
                    .map_err(|error| error.to_string())?
            );
        }
        "structural-width-development" => {
            let field_bits = parse_field_bits_argument()?;
            println!(
                "{}",
                serde_json::to_string_pretty(&run_structural_width_development(field_bits)?)
                    .map_err(|error| error.to_string())?
            );
        }
        "structural-width-holdout" => {
            let field_bits = parse_field_bits_argument()?;
            println!(
                "{}",
                serde_json::to_string_pretty(&run_structural_width_holdout(field_bits)?)
                    .map_err(|error| error.to_string())?
            );
        }
        _ => return Err(format!("unknown command {command:?}")),
    }
    Ok(())
}

fn parse_field_bits_argument() -> Result<u32, String> {
    let mut arguments = std::env::args().skip(2);
    let field_bits = arguments
        .next()
        .ok_or("structural-width command requires FIELD_BITS")?
        .parse::<u32>()
        .map_err(|error| format!("parse FIELD_BITS: {error}"))?;
    if arguments.next().is_some() {
        return Err("structural-width command accepts exactly one FIELD_BITS argument".into());
    }
    Ok(field_bits)
}

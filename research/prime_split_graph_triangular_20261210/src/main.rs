use serde_json::json;
use split_graph_shared_extractor::{digest, run};
use std::fs;
use std::path::Path;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 7 || args[1] != "run" || args[5] != "--admission-receipt" {
        return Err("usage: split-graph-shared-extractor run PROTOCOL.json PANEL_ROOT FRESH_OUTPUT --admission-receipt RECEIPT.json".into());
    }
    let binary_sha256 = digest(&fs::read(std::env::current_exe()?)?);
    let outcome = run(
        Path::new(&args[2]),
        Path::new(&args[3]),
        Path::new(&args[4]),
        Path::new(&args[6]),
        &binary_sha256,
    )?;
    println!(
        "{}",
        json!({
            "exactness_passed": outcome.exactness_passed,
            "result_sha256": outcome.result_sha256,
            "systems": outcome.systems,
            "outcome": outcome.component_outcome,
        })
    );
    if !outcome.exactness_passed {
        return Err("exactness gate failed; retained result describes every mismatch".into());
    }
    Ok(())
}

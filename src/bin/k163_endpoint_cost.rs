//! Native producer/checker for the preregistered K-163 endpoint cost study.
//!
//! `prepare` executes the expensive public forward/dual producer and emits an
//! endpoint fixture. `prepare-retained` derives the same fixture from the
//! digest-bound retained certificate. `check` performs deterministic
//! exact/counting checks. Neither command is a timing benchmark; admitted wall
//! measurements use a separate bench-record wrapper after the checkpoint gate
//! passes.

use std::{fs, path::Path};

use crypto_lib::cryptanalysis::k163_endpoint_cost::{CostContext, EndpointFixture, ScalarPanel};
use crypto_lib::cryptanalysis::k163_isogeny_admission::retained_forward_dual;
use serde_json::json;

fn read_json<T: serde::de::DeserializeOwned>(path: &Path) -> Result<T, String> {
    let bytes = fs::read(path).map_err(|error| format!("{}: {error}", path.display()))?;
    serde_json::from_slice(&bytes).map_err(|error| format!("{}: {error}", path.display()))
}

fn main() {
    if let Err(error) = run() {
        eprintln!("k163-endpoint-cost: {error}");
        std::process::exit(1);
    }
}

fn run() -> Result<(), String> {
    let mut args = std::env::args().skip(1);
    match args.next().as_deref() {
        Some("prepare") => {
            if args.next().is_some() {
                return Err("usage: k163_endpoint_cost prepare".into());
            }
            let result = retained_forward_dual()?;
            let fixture = EndpointFixture::from_forward_dual(&result)?;
            fixture.validate_subgroup()?;
            println!(
                "{}",
                serde_json::to_string_pretty(&fixture).map_err(|error| error.to_string())?
            );
        }
        Some("prepare-retained") => {
            if args.next().is_some() {
                return Err("usage: k163_endpoint_cost prepare-retained".into());
            }
            let fixture = EndpointFixture::from_retained_certificate()?;
            fixture.validate_subgroup()?;
            println!(
                "{}",
                serde_json::to_string_pretty(&fixture).map_err(|error| error.to_string())?
            );
        }
        Some("check") => {
            let fixture_path = args
                .next()
                .ok_or("usage: k163_endpoint_cost check FIXTURE PANEL")?;
            let panel_path = args
                .next()
                .ok_or("usage: k163_endpoint_cost check FIXTURE PANEL")?;
            if args.next().is_some() {
                return Err("usage: k163_endpoint_cost check FIXTURE PANEL".into());
            }
            let fixture: EndpointFixture = read_json(Path::new(&fixture_path))?;
            let panel: ScalarPanel = read_json(Path::new(&panel_path))?;
            fixture.validate_subgroup()?;
            let scalars = panel.validate()?;
            let context = CostContext::new(&fixture)?;
            let mut observations = Vec::new();
            for scalar in &scalars {
                context.cross_check(scalar)?;
                for arm in panel.arm_order_by_round[0].iter().copied() {
                    observations.push(context.execute_counted(arm, scalar));
                }
            }
            println!(
                "{}",
                serde_json::to_string_pretty(&json!({
                    "schema": "k163-degree45641-endpoint-cost-check-v1",
                    "fixture": fixture,
                    "study_id": panel.study_id,
                    "scalar_count": scalars.len(),
                    "all_source_arms_equal": true,
                    "all_outputs_on_named_curve": true,
                    "observations": observations,
                    "scope": "deterministic correctness and field-operation census; no admitted timing, DLP or weak-curve result"
                }))
                .map_err(|error| error.to_string())?
            );
        }
        _ => {
            return Err(
                "usage: k163_endpoint_cost prepare | prepare-retained | check FIXTURE PANEL".into(),
            )
        }
    }
    Ok(())
}

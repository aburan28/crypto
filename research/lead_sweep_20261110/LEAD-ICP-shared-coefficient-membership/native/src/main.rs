use shared_coefficient_membership::{census, cli_selftest, compare_replay};
use shared_coefficient_membership::m3::{compare_m3_replay, m3_cost};
use shared_coefficient_membership::report::m3_report;
use std::error::Error;
use std::path::PathBuf;

fn usage() {
    eprintln!(
        "usage:\n  shared-coefficient-membership selftest\n  shared-coefficient-membership census --manifest PATH --trials-out PATH --summary-out PATH\n  shared-coefficient-membership compare --left-trials PATH --right-trials PATH --left-summary PATH --right-summary PATH --out PATH\n  shared-coefficient-membership m3-cost --manifest PATH --rows-out PATH --summary-out PATH --aa-out PATH --negative-out PATH\n  shared-coefficient-membership m3-compare --left-rows PATH --right-rows PATH --left-summary PATH --right-summary PATH --out PATH\n  shared-coefficient-membership m3-report --summary PATH --md-out PATH --svg-out PATH --pdf-out PATH"
    );
}

fn value_after(args: &[String], flag: &str) -> Result<PathBuf, Box<dyn Error>> {
    let index = args
        .iter()
        .position(|arg| arg == flag)
        .ok_or_else(|| format!("missing {flag}"))?;
    let value = args
        .get(index + 1)
        .ok_or_else(|| format!("missing value after {flag}"))?;
    Ok(PathBuf::from(value))
}

fn run() -> Result<(), Box<dyn Error>> {
    let args = std::env::args().collect::<Vec<_>>();
    match args.get(1).map(String::as_str) {
        Some("selftest") => {
            println!("{}", serde_json::to_string(&cli_selftest()?)?);
        }
        Some("census") => {
            let summary = census(
                &value_after(&args, "--manifest")?,
                &value_after(&args, "--trials-out")?,
                &value_after(&args, "--summary-out")?,
            )?;
            println!("{}", serde_json::to_string(&summary)?);
        }
        Some("compare") => {
            let comparison = compare_replay(
                &value_after(&args, "--left-trials")?,
                &value_after(&args, "--right-trials")?,
                &value_after(&args, "--left-summary")?,
                &value_after(&args, "--right-summary")?,
                &value_after(&args, "--out")?,
            )?;
            println!("{}", serde_json::to_string(&comparison)?);
        }
        Some("m3-cost") => {
            let summary = m3_cost(
                &value_after(&args, "--manifest")?,
                &value_after(&args, "--rows-out")?,
                &value_after(&args, "--summary-out")?,
                &value_after(&args, "--aa-out")?,
                &value_after(&args, "--negative-out")?,
            )?;
            println!("{}", serde_json::to_string(&summary)?);
        }
        Some("m3-compare") => {
            let comparison = compare_m3_replay(
                &value_after(&args, "--left-rows")?,
                &value_after(&args, "--right-rows")?,
                &value_after(&args, "--left-summary")?,
                &value_after(&args, "--right-summary")?,
                &value_after(&args, "--out")?,
            )?;
            println!("{}", serde_json::to_string(&comparison)?);
        }
        Some("m3-report") => {
            m3_report(
                &value_after(&args, "--summary")?,
                &value_after(&args, "--md-out")?,
                &value_after(&args, "--svg-out")?,
                &value_after(&args, "--pdf-out")?,
            )?;
        }
        _ => {
            usage();
            return Err("expected selftest, census, compare, m3-cost, m3-compare, or m3-report subcommand".into());
        }
    }
    Ok(())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("error: {error}");
        std::process::exit(1);
    }
}

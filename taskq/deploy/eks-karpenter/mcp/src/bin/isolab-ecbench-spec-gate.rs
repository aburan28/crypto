//! Offline structural launch gate. Never submits work or runs ECBench.
use std::io::Read;

fn check() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args_os().skip(1);
    let path = args
        .next()
        .ok_or("usage: isolab-ecbench-spec-gate SPEC.json")?;
    if args.next().is_some() {
        return Err("usage: isolab-ecbench-spec-gate SPEC.json".into());
    }
    const LIMIT: u64 = 1024 * 1024;
    let mut bytes = Vec::new();
    std::fs::File::open(path)?
        .take(LIMIT + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() as u64 > LIMIT {
        return Err("spec exceeds 1 MiB".into());
    }
    let spec = serde_json::from_slice(&bytes)?;
    isolab_eks_mcp::validate_benchmark_spec(&spec)?;
    println!("structural spec gate passed; measurement admission remains required");
    Ok(())
}

fn main() {
    if let Err(error) = check() {
        eprintln!("spec gate: {error}");
        std::process::exit(2);
    }
}

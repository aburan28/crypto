//! Exercise the real frozen callers, separately from parent semantic canaries.
use std::{
    fs,
    io::Write,
    path::Path,
    process::{Command, Stdio},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 3 {
        return Err("usage: entry-refusals FROZEN_WORKERS NEW_RESULT".into());
    }
    let root = Path::new(&args[1]);
    let result = Path::new(&args[2]);
    let mut rows = vec![];
    for worker in ["tree", "heap", "lazy"] {
        for mode in ["bare", "forged-qualified-profile"] {
            let output = result.with_file_name(format!("entry-{worker}-{mode}-must-not-exist"));
            if output.exists() {
                return Err("refusal output already exists".into());
            }
            let mut cmd = Command::new(root.join(worker));
            cmd.args(["root-exhaustive-flat-dag", "packed", "packed-batch"])
                .arg(&output)
                .stdin(Stdio::null());
            if mode != "bare" {
                cmd.arg("--canonical-qualified")
                    .env("RELATION_CANONICAL_APPROVED", "true")
                    .env("RELATION_PROFILE_VALIDATED", "true");
            }
            let response = cmd.output()?;
            let stderr = String::from_utf8_lossy(&response.stderr);
            if response.status.success() || !response.stdout.is_empty() || output.exists()
                || !stderr.contains("qualification-only worker: --qualify required; canonical timing condition pending") {
                return Err(format!("{worker}/{mode}: wrong refusal: {stderr}").into());
            }
            rows.push(format!("{{\"worker\":\"{worker}\",\"mode\":\"{mode}\",\"exit\":{},\"specific_entry_refusal\":true,\"stdout_empty\":true,\"output_absent\":true}}", response.status.code().ok_or("signal exit")?));
        }
    }
    if rows.len() != 6 {
        return Err("entry refusal roster".into());
    }
    let mut file = fs::OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(result)?;
    writeln!(file, "{{\"schema\":\"actual-native-frontier-frozen-entry-refusals/v1\",\"actual_refusals\":6,\"comparative_timing_observations\":0,\"records\":[{}]}}", rows.join(","))?;
    file.sync_all()?;
    println!("6 actual frozen caller entry refusals; no application clocks/files");
    Ok(())
}

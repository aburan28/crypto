//! Focused build of the unchanged production evaluator module.
//! This does not contain or claim the full ecbench ECDLP runner.
extern crate self as crypto_lib;

#[allow(dead_code)]
#[path = "../../../../src/cryptanalysis/ecbench/isolation.rs"]
pub mod runtime_isolation;
#[allow(dead_code)]
#[path = "../../../../src/cryptanalysis/ecbench/signals.rs"]
pub mod runtime_signals;
pub mod cryptanalysis {
    pub mod ecbench {
        pub use crate::runtime_isolation as isolation;
        pub use crate::runtime_signals as signals;
    }
}

/// File identity facade for the unchanged evaluator's library/binary checks.
/// Same streaming SHA256 contract as the production store; no field arithmetic.
pub mod store {
    use sha2::{Digest, Sha256};
    use std::{fs, io::Read, path::Path};
    pub fn hash_file(path: &Path) -> Result<(String, u64), String> {
        let mut file = fs::File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let mut hasher = Sha256::new();
        let mut buf = vec![0u8; 1 << 20];
        let mut total = 0u64;
        loop {
            let n = file
                .read(&mut buf)
                .map_err(|e| format!("{}: {e}", path.display()))?;
            if n == 0 {
                break;
            }
            hasher.update(&buf[..n]);
            total += n as u64;
        }
        Ok((hex::encode(hasher.finalize()), total))
    }
}

#[path = "../../../../src/bin/ecbench/isogeny_eval.rs"]
mod isogeny_eval;

use clap::{Parser, Subcommand};
use std::path::PathBuf;
#[derive(Parser)]
#[command(about = "Focused Rust isogeny constructor; unchanged ecbench module")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}
#[derive(Subcommand)]
enum Cmd {
    /// Bounded native coordinates only; independent source/quotient checks pending.
    IsogenyCandidate(isogeny_eval::candidate::Args),
    /// Installation identity only; no curve operation or benchmark.
    Identity {
        #[arg(long)]
        path: PathBuf,
        #[arg(long)]
        expected: String,
    },
    /// Complete ordinary-curve quotient/point evaluation, subject to run gates.
    IsogenyEvaluate {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long)]
        native_library: PathBuf,
        #[arg(long)]
        native_sha256: String,
        #[arg(long, default_value = "1")]
        twist_scale: String,
        #[arg(long)]
        max_window: usize,
        #[arg(long)]
        block: usize,
        #[arg(long, default_value_t = 0)]
        baby_window: usize,
        #[arg(long, default_value_t = 64)]
        projective_batch: usize,
        #[arg(long, default_value = runtime_isolation::DEFAULT_LOCK)]
        lock: String,
    },
}
fn run() -> Result<(), String> {
    match Cli::parse().cmd {
        Cmd::IsogenyCandidate(args) => isogeny_eval::candidate::run(&args),
        Cmd::Identity { path, expected } => {
            let (sha, bytes) = store::hash_file(&path)?;
            if sha != expected {
                return Err("identity mismatch".into());
            }
            println!(
                "{}",
                serde_json::json!({"sha256":sha,"bytes":bytes,"scope":"file identity only; no mathematics"})
            );
            Ok(())
        }
        Cmd::IsogenyEvaluate {
            input,
            out,
            native_library,
            native_sha256,
            twist_scale,
            max_window,
            block,
            baby_window,
            projective_batch,
            lock,
        } => isogeny_eval::run(
            &input,
            &out,
            &native_library,
            &native_sha256,
            &twist_scale,
            max_window,
            block,
            baby_window,
            projective_batch,
            &lock,
        ),
    }
}
fn main() {
    if let Err(error) = run() {
        eprintln!("{error}");
        std::process::exit(2);
    }
}

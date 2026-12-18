//! Research CLI: read-only curve inspection and bounded known-answer experiments.
#[path = "ic/bench.rs"]
mod bench;
#[path = "ic/boundary.rs"]
mod boundary;
#[path = "ic/corpus.rs"]
mod corpus;
#[path = "icx/cubic_external.rs"]
mod cubic_external;
#[path = "icx/cubic_route.rs"]
mod cubic_route;
#[path = "ic/descent.rs"]
mod descent;
#[path = "ic/ecc2k130.rs"]
mod ecc2k130;
#[path = "ic/experiment.rs"]
mod experiment;
#[path = "ic/fixed.rs"]
mod fixed;
#[path = "ic/install.rs"]
mod install;
#[path = "ic/large_prime.rs"]
mod large_prime;
#[path = "ic/log_store.rs"]
mod log_store;
#[path = "ic/oversample.rs"]
mod oversample;
#[path = "ic/params.rs"]
mod params;
#[path = "ic/plan.rs"]
mod plan;
#[path = "ic/price.rs"]
mod price;
#[path = "ic/prime.rs"]
mod prime;
#[path = "icx/prime_external.rs"]
mod prime_external;
#[path = "ic/prime_orbit.rs"]
mod prime_orbit;
#[path = "ic/progress.rs"]
mod progress;
#[path = "ic/rho.rs"]
mod rho;
#[path = "../cli_summation_gb.rs"]
mod summation_gb;
#[path = "ic/summation_roots.rs"]
mod summation_roots;
#[path = "ic/sweep/mod.rs"]
mod sweep;
#[path = "ic/tensor.rs"]
mod tensor;
#[path = "ic/update.rs"]
mod update;
#[path = "ic/workflow.rs"]
mod workflow;

/// Release version embedded at build time. The release job sets
/// `CRYPTO_CLI_VERSION`; a developer build falls back to the crate version.
pub const VERSION: &str = match option_env!("CRYPTO_CLI_VERSION") {
    Some(version) => version,
    None => env!("CARGO_PKG_VERSION"),
};

use clap::{Args, Parser, Subcommand};
use serde_json::{json, Value};
use std::{
    fs::{File, OpenOptions},
    io::{Read, Write},
    path::PathBuf,
    process::ExitCode,
    sync::OnceLock,
};

#[derive(Parser)]
#[command(
    name = "ic",
    version = VERSION,
    about = "Curve inspection and index-calculus research, including explicit public EC targets"
)]
#[command(
    long_about = "Inspect named/custom curves, generate reproducible known-answer fixtures, run index-calculus pipelines, compare factor-base candidates, or search for high-yield factor bases. Solve-prime and solve-cubic accept caller-supplied public EC targets. Bare ic runs the default synthetic example. A bare curve name (for example ic ecc2k-130) performs inspection only. The fixed subcommand accepts explicit K_0 parameters and points with full-width coordinates."
)]
struct Cli {
    #[command(subcommand)]
    command: Option<Action>,
    /// Shorthand for inspecting a named curve; use ic list for names.
    #[arg(value_name = "CURVE")]
    profile: Option<String>,
    #[command(flatten)]
    run: experiment::RunArgs,
    /// Print a machine-readable JSON report, without progress text.
    #[arg(long, global = true)]
    json: bool,
    /// Live stages and relations; -vv adds point coordinates, -vvv includes unsuccessful attempts. Suppressed by --json.
    #[arg(short, long, global = true, action = clap::ArgAction::Count)]
    verbose: u8,
    /// Write the JSON report to a new file; existing files are never overwritten.
    #[arg(long, global = true)]
    out: Option<PathBuf>,
    /// Publish --out through the configured artifact store under a new logical name.
    #[arg(long, global = true, requires = "out")]
    store_name: Option<String>,
    /// GPU offload: off (default), auto (discover workers) or a worker executable. Every offloaded
    /// result is re-verified on the CPU and a worker failure falls back to the CPU path.
    #[arg(
        long,
        global = true,
        value_name = "off|auto|WORKER",
        default_value = "off"
    )]
    gpu: String,
}
#[derive(Subcommand)]
#[allow(clippy::large_enum_variant)]
enum Action {
    /// List built-in inspection profiles.
    List,
    /// Validate mathematical parameters; never solve an imported target.
    Inspect(InspectArgs),
    /// Run the pipeline on an internally generated known-answer instance.
    Run(experiment::RunArgs),
    /// Generate a reproducible parameter JSON with a random known-answer point.
    Generate(experiment::GenerateArgs),
    /// Compare bounded factor-base candidates using training and holdout fixtures.
    Compare(experiment::CompareArgs),
    /// Search divisor, union and pruned factor bases by exact relation yield, then validate.
    Search(experiment::SearchArgs),
    /// Precompute the factor-base logarithm database once for a curve.
    Logs(experiment::LogsArgs),
    /// Recover a target's logarithm by descent, reusing a saved database.
    Solve(experiment::SolveArgs),
    /// Run or resume a staged select → collect → logs → solve pipeline from a parameter file (or act as a collection worker).
    Workflow(workflow::WorkflowArgs),
    /// Persist and resume index calculus on fixed K_0 parameters through degree 131.
    Fixed(fixed::FixedArgs),
    /// Watch ECC2K-130 relation collection with live progress and a JSONL export.
    Ecc2k130(ecc2k130::Ecc2k130Args),
    /// Check for or install a newer macOS `ic` + `crax` release bundle.
    Update(update::UpdateArgs),
    /// Price every index-calculus variant of the prime, generic-binary and Koblitz regimes in one unit against the generic floor and a counted Pollard rho, with fitted exponents.
    Boundary(boundary::BoundaryArgs),
    /// Write a benchmark corpus of Weil-descended Semaev S4 instances (Magma, DIMACS+XOR, CNF, ANF) with certified labels and planted witnesses.
    Corpus(corpus::CorpusArgs),
    /// Measure the degree a Weil-descent system actually reaches, against the degree a semi-regular system of the same shape would, with the operation count, wall time and peak footprint beside it.
    Descent(descent::DescentArgs),
    /// The configuration the measured evidence says to run on a curve: every pipeline stage with its rule, reason and sources, and the expected gap to the matched rho.
    Plan(plan::PlanArgs),
    /// Run index-calculus configurations end to end and compare them: plug a factor base, a target source, a decomposition oracle, a polynomial solver and a relation matrix together, and see every stage's cost in one unit.
    Bench(bench::BenchArgs),
    /// Price every decomposition oracle on R and on R − P + Q pairwise: does a solver charge the same for a swapped target?
    Swap(boundary::SwapArgs),
    /// Run the counted Pollard-rho references paired (the frozen plain walk, the tuned walk, the negation-map walk that is the matched reference), or re-price a frozen boundary or bench report against the matched one.
    Rho(rho::RhoArgs),
    /// Price the workflow's pipeline phase by phase: the same calls in memory on one thread, each phase on its own clock, converted at one batched addition measured in the same process, beside batch rho on the same targets with its step priced.
    Price(price::PriceArgs),
    /// Measure relation oversampling in the logarithm precompute: one pool per seed past full rank, prefixes solved at each surplus fraction, paired rows.
    Oversample(oversample::OversampleArgs),
    /// Import the ECBench binary-curve battery and run bounded exact
    /// n−1 index calculus with the zero/single/double-large-prime variation.
    LargePrime(large_prime::LargePrimeArgs),
    /// Measure the exact pair-sum yield of a small-x factor base on a
    /// prime-field curve (NIST P-192 or small prime fixtures with common hits).
    Prime(prime::PrimeArgs),
    /// Run the scaled automorphism-orbit prime-field IC pipeline; relation
    /// walks support affine or batched Jacobian coordinates.
    PrimeOrbit(prime_orbit::PrimeArgs),
    /// Find roots of point-origin prime-field Semaev specializations through signed curve sums.
    SummationRoots(summation_roots::SummationRootsArgs),
    /// Compute the reduced lex S4 basis on a shared domain (up to 4096 roots).
    SummationGb(summation_gb::SummationGbArgs),
    /// Run bounded EC index calculus on an explicit prime-field public target.
    SolvePrime(prime_external::PrimeArgs),
    /// Run bounded prime-field EC index calculus from a checked JSON target artifact.
    SolvePrimeFile(prime_external::PrimeFileArgs),
    /// Generate bounded certified prime-field IW1 isogeny routes for a public target.
    PrimeRouteGenerate(prime_external::PrimeRouteGenerateArgs),
    /// Run bounded EC index calculus on an explicit cubic-field public target.
    SolveCubic(cubic_external::CubicArgs),
    /// Enumerate bounded rational j-neighbours over an exact cubic field.
    CubicGraph(cubic_route::GraphArgs),
    /// Generate a checked one-hop cubic Vélu route for a rational prime-order kernel.
    CubicRouteGenerate(cubic_route::GenerateArgs),
    /// Search index-calculus configurations with an Optuna-style sweeper: a
    /// typed conditional space, a TPE sampler, median pruning over a ladder
    /// of sizes, and an append-only resumable store.  The objective is the
    /// §5a-banded S against a frozen baseline, projected to the target size.
    Sweep(sweep::SweepArgs),
    /// Run one pipeline configuration and print one scored, classified
    /// record: the unit `ic sweep` optimises over.  The score is a function
    /// of operation counts alone.
    SweepTrial(sweep::trial::TrialArgs),
    /// Toy index calculus with relations found by Boolean tensor contraction
    /// (crates/ecdl-tensor-ic): gadget-network shape table, or a solved toy
    /// instance. Exponential counters; no speedup is claimed.
    Tensor(tensor::TensorArgs),
}
#[derive(Args)]
#[group(required = true, multiple = false)]
struct InspectArgs {
    #[arg(long)]
    curve: Option<String>,
    #[arg(long)]
    file: Option<PathBuf>,
}
fn inspect(args: InspectArgs) -> Result<Value, String> {
    if let Some(name) = args.curve {
        let p = params::named(&name)?;
        params::inspect(
            p,
            format!("builtin:{name}; local repository parameter definitions"),
        )
    } else {
        let path = args.file.ok_or("supply --curve or --file")?;
        let (p, hash) = params::load(&path)?;
        params::inspect(p, format!("file BLAKE3:{hash}"))
    }
}
fn execute(cli: &Cli) -> Result<Value, String> {
    if cli.command.is_some() && cli.profile.is_some() {
        return Err("a curve-name shortcut cannot be combined with a subcommand".into());
    }
    if (cli.command.is_some() || cli.profile.is_some()) && cli.run != experiment::RunArgs::default()
    {
        return Err("root-level experiment options apply only to the default run; put run/compare options after their subcommand".into());
    }
    match &cli.command {
        Some(Action::List) => Ok(
            json!({"schema_version":1,"operation":"list","status":"complete","curves":params::names()}),
        ),
        Some(Action::Inspect(args)) => inspect(InspectArgs {
            curve: args.curve.clone(),
            file: args.file.clone(),
        }),
        Some(Action::Generate(args)) => experiment::generate(args.clone()),
        Some(Action::Compare(args)) => experiment::compare(args.clone(), cli.json),
        Some(Action::Search(args)) => experiment::search(args.clone(), cli.json),
        Some(Action::Logs(args)) => experiment::logs(args.clone(), cli.json),
        Some(Action::Solve(args)) => experiment::solve(args.clone(), cli.json),
        Some(Action::Workflow(args)) => workflow::run(args.clone(), cli.json),
        Some(Action::Fixed(args)) => fixed::run(args.clone()),
        Some(Action::Ecc2k130(args)) => {
            let mut args = args.clone();
            // `ecc2k130` turns live progress on by default; the global JSON
            // contract wins unless the user asks for a human report.
            if cli.json {
                args.quiet = true;
            }
            ecc2k130::run(args)
        }
        Some(Action::Update(args)) => update::run(args.clone()),
        Some(Action::Boundary(args)) => boundary::run(args.clone(), cli.json),
        Some(Action::Corpus(args)) => corpus::run(args.clone()),
        Some(Action::Descent(args)) => descent::run(args.clone(), cli.json),
        Some(Action::Plan(args)) => plan::run(args.clone(), cli.json),
        Some(Action::Bench(args)) => bench::run(args.clone(), cli.json),
        Some(Action::Swap(args)) => boundary::swap(args.clone(), cli.json),
        Some(Action::Rho(args)) => rho::run(args.clone(), cli.json),
        Some(Action::Price(args)) => price::run(args.clone(), cli.json),
        Some(Action::Oversample(args)) => oversample::run(args.clone(), cli.json),
        Some(Action::LargePrime(args)) => large_prime::run(args.clone()),
        Some(Action::Prime(args)) => prime::run(args.clone()),
        Some(Action::PrimeOrbit(args)) => prime_orbit::run(args.clone(), cli.json),
        Some(Action::SummationRoots(args)) => summation_roots::run(args.clone()),
        Some(Action::SummationGb(args)) => summation_gb::run(args),
        Some(Action::SolvePrime(args)) => prime_external::solve(args),
        Some(Action::SolvePrimeFile(args)) => prime_external::solve_file(args),
        Some(Action::PrimeRouteGenerate(args)) => prime_external::generate_route(args),
        Some(Action::SolveCubic(args)) => cubic_external::solve(args),
        Some(Action::CubicGraph(args)) => cubic_route::enumerate_j(args),
        Some(Action::CubicRouteGenerate(args)) => cubic_route::generate(args),
        Some(Action::Sweep(args)) => sweep::run_sweep(args.clone(), cli.json),
        Some(Action::SweepTrial(args)) => sweep::trial::run(args.clone()),
        Some(Action::Tensor(args)) => tensor::run(args.clone(), cli.json),
        Some(Action::Run(args)) => experiment::run(args.clone(), cli.json),
        None => {
            if let Some(name) = &cli.profile {
                inspect(InspectArgs {
                    curve: Some(name.clone()),
                    file: None,
                })
            } else {
                experiment::run(cli.run.clone(), cli.json)
            }
        }
    }
}
/// Provenance, captured **at start-up** and cached.
///
/// Both of these used to be read when the report was assembled, which on a
/// run of any length is the wrong moment: a rebuild during the run replaces
/// the executable, so `current_exe` no longer opens (the hash came out
/// `null`), and a commit made during the run is the one `git rev-parse`
/// answers with — so a report could name a commit whose code never ran.
/// Reading both before any work makes the pair describe the binary that
/// produced the numbers.
///
/// The executable hash is the expensive of the two — a release `ic` is
/// ~90 MB, and reading and hashing it in front of the pipeline cost
/// 46 % of a whole `k0n31` run on a shared host (perf, 2026-12-15).  It
/// now runs on a worker thread started at the same moment: the mapping
/// still pins the file the run was launched from, the digest is the same
/// sequential BLAKE3 of the whole file, and the report joins the worker
/// when it is assembled, by which time the work has hidden the hash.
static BINARY_HASH: OnceLock<Option<String>> = OnceLock::new();
static GIT_COMMIT: OnceLock<Option<String>> = OnceLock::new();
/// The executable-hash worker's result channel, set by `start_binary_hash`.
/// `Receiver` is `Send` but not `Sync`; `recv` takes `&self`, and only the
/// report thread ever joins this one, so the wrapper is sound.
struct SyncReceiver(std::sync::mpsc::Receiver<Option<String>>);
// SAFETY: `Receiver::recv` takes `&self`; concurrent receives are safe.
unsafe impl Sync for SyncReceiver {}
static BINARY_HASH_WORKER: OnceLock<SyncReceiver> = OnceLock::new();

/// Hash of the executable that is producing this report.
pub fn binary_hash() -> Option<String> {
    BINARY_HASH
        .get_or_init(|| match BINARY_HASH_WORKER.get() {
            Some(rx) => rx.0.recv().ok().flatten(),
            // A caller that never went through `start_binary_hash` hashes
            // synchronously, as before.
            None => compute_binary_hash(),
        })
        .clone()
}

/// Open the executable and start hashing it on a worker thread.  Called
/// before any work; `binary_hash()` joins the worker when the report is
/// assembled.  If the thread cannot start, the hash is computed here so
/// the receipt still describes the launch-time binary.
fn start_binary_hash() {
    static STARTED: OnceLock<()> = OnceLock::new();
    if STARTED.set(()).is_err() {
        return;
    }
    let (tx, rx) = std::sync::mpsc::channel();
    let spawned = std::thread::Builder::new()
        .name("ic-binary-hash".into())
        .spawn(move || {
            let _ = tx.send(compute_binary_hash());
        })
        .is_ok();
    let _ = BINARY_HASH_WORKER.set(SyncReceiver(rx));
    if !spawned {
        // `tx` went with the failed spawn; the receiver will disconnect,
        // so resolve the receipt on this thread.
        BINARY_HASH.get_or_init(compute_binary_hash);
    }
}

/// The source commit embedded when this executable was built.
pub fn git_commit() -> Option<String> {
    GIT_COMMIT.get_or_init(compute_git_commit).clone()
}

fn compute_git_commit() -> Option<String> {
    crypto_lib::build_provenance::git_commit().map(str::to_owned)
}

/// The whole executable, hashed sequentially — the digest is the same one
/// the old read-into-buffer loop produced, byte for byte.  The mapping is
/// read-only and private: it pins the file the run was launched from
/// against a rename-based rebuild, and it spares the pipeline a 90 MB
/// copy through the page cache.
fn compute_binary_hash() -> Option<String> {
    let path = std::env::current_exe().ok()?;
    let file = File::open(&path).ok()?;
    let len = file.metadata().ok()?.len() as usize;
    // SAFETY: the mapping is read-only, `[0, len)` is the file's size at
    // open time, and `file` keeps the descriptor alive for the mapping's
    // lifetime; `ptr` is `MAP_FAILED` or a fresh anonymous-file mapping of
    // exactly `len` bytes.
    let ptr = unsafe {
        libc::mmap(
            std::ptr::null_mut(),
            len,
            libc::PROT_READ,
            libc::MAP_PRIVATE,
            std::os::fd::AsRawFd::as_raw_fd(&file),
            0,
        )
    };
    if ptr == libc::MAP_FAILED {
        // Fall back to the old read path rather than drop the receipt.
        let mut file = File::open(&path).ok()?;
        let mut hasher = blake3::Hasher::new();
        let mut buffer = [0u8; 65536];
        loop {
            let n = file.read(&mut buffer).ok()?;
            if n == 0 {
                break;
            }
            hasher.update(&buffer[..n]);
        }
        return Some(hasher.finalize().to_hex().to_string());
    }
    // SAFETY: the mapping covers `[ptr, ptr + len)` for the file's whole
    // size; BLAKE3 only reads it.
    let slice = unsafe { std::slice::from_raw_parts(ptr as *const u8, len) };
    let mut hasher = blake3::Hasher::new();
    for chunk in slice.chunks(1 << 20) {
        hasher.update(chunk);
    }
    let hex = hasher.finalize().to_hex().to_string();
    // SAFETY: the mapping was just created and nothing else references it.
    unsafe { libc::munmap(ptr, len) };
    Some(hex)
}
/// One line for the `linear_algebra` object of a logs report.
fn linear_algebra_summary(la: &Value) -> String {
    let mut line = format!(
        "{} ({} attempts, {:.3}s)",
        la["mode"].as_str().unwrap_or("?"),
        la["attempts"],
        la["seconds"].as_f64().unwrap_or(0.0)
    );
    if let Some(s) = la.get("sparse").filter(|v| !v.is_null()) {
        let f = &s["filter"];
        line.push_str(&format!(
            "; filtered {} rows × {} columns to a core of {} ({} singletons, {} excess rows, {} merged)",
            f["rows_in"], f["columns_in"], s["core_dimension"], f["singletons_removed"],
            f["excess_rows_removed"], f["merged_columns"]
        ));
        if let Some(w) = s.get("wiedemann").filter(|v| !v.is_null()) {
            line.push_str(&format!(
                "; block Wiedemann {}×{}, {} Krylov terms, {} products",
                w["block_m"], w["block_n"], w["sequence_length"], w["products"]
            ));
        }
    }
    line
}

fn display(report: &Value) {
    match report["operation"].as_str() {
        Some("plan") => plan::display(report),
        Some("tensor-scale" | "tensor-demo") => tensor::display(report),
        Some("inspect") => {
            println!(
                "Curve: {}\nInspection: {}",
                report["parameters"]["name"].as_str().unwrap_or("?"),
                report["status"].as_str().unwrap_or("?")
            );
            for check in report["checks"].as_array().into_iter().flatten() {
                println!(
                    "  {}: {} — {}",
                    check["name"].as_str().unwrap_or("?"),
                    check["status"].as_str().unwrap_or("?"),
                    check["details"].as_str().unwrap_or("")
                );
            }
            println!("Capabilities: inspection only; imported-target solving is unavailable.");
        }
        Some("run") => {
            println!("Run: {}", report["status"].as_str().unwrap_or("?"));
            if let Some(result) = report.get("result") {
                println!(
                    "Expected: {}; recovered: {}; verified: {}",
                    result["expected"], result["recovered"], result["verified"]
                );
            }
            println!(
                "Counts: {}\nResources: {}",
                report["counts"], report["resources"]
            );
        }
        Some("compare") => {
            println!(
                "Comparison: {}; selected factor: {}",
                report["status"], report["selected_factor_index"]
            );
            for candidate in report["candidates"].as_array().into_iter().flatten() {
                println!(
                    "  factor {}: eligible {}; median process seconds {}",
                    candidate["factor_index"],
                    candidate["eligible"],
                    candidate["median_process_seconds"]
                );
            }
            println!("Scope: {}", report["scope"]);
        }
        Some("search") => {
            println!(
                "Search: {}; {} candidates scored on {} targets{}",
                report["status"],
                report["candidate_count"],
                report["targets"],
                if report["exhaustive_targets"] == true {
                    " (whole subgroup)"
                } else {
                    " (sampled)"
                }
            );
            for (i, c) in report["candidates"]
                .as_array()
                .into_iter()
                .flatten()
                .take(10)
                .enumerate()
            {
                println!(
                    "  #{:<2} {:<22} points {:>5} columns {:>4} coverage {:>6} expected trials {}",
                    i + 1,
                    c["family"].as_str().unwrap_or("?"),
                    c["points"],
                    c["unknowns"],
                    c["coverage"]
                        .as_f64()
                        .map_or("—".to_string(), |v| format!("{v:.3}")),
                    c["expected_trials"]
                        .as_f64()
                        .map_or("∞".to_string(), |v| format!("{v:.1}"))
                );
            }
            for v in report["validation"]["runs"]
                .as_array()
                .into_iter()
                .flatten()
            {
                println!(
                    "  validated #{}: eligible {}; median process seconds {}",
                    v["rank"], v["eligible"], v["median_process_seconds"]
                );
            }
            match report["selected"].get("spec") {
                Some(spec) => println!("Selected: {spec}"),
                None => println!("Selected: none"),
            }
            if let Some(path) = report["spec_out"].as_str() {
                println!("Recipe saved: {path}");
            }
        }
        Some("logs") => {
            println!(
                "Logs: {}; {} columns; {} trials; {} relations",
                report["status"],
                report["counts"]["columns"],
                report["counts"]["trials"],
                report["counts"]["relations"]
            );
            if let Some(la) = report.get("linear_algebra").filter(|v| !v.is_null()) {
                println!("Linear algebra: {}", linear_algebra_summary(la));
            }
            if let Some(path) = report["out"].as_str() {
                println!("Database saved: {path}");
            } else if let Some(reason) = report["reason"].as_str() {
                println!("Reason: {reason}");
            }
        }
        Some("solve") => {
            println!(
                "Solve: {}; database columns {} (re-verified)",
                report["status"], report["database"]["columns"]
            );
            if let Some(result) = report.get("result") {
                println!(
                    "Expected: {}; recovered: {}; verified: {}; descent trials: {}",
                    result["expected"],
                    result["recovered"],
                    result["verified"],
                    report["counts"]["descent_trials"]
                );
            }
        }
        Some("workflow") => {
            println!(
                "Workflow: {}; run {}{}; {}",
                report["status"],
                report["run_number"],
                if report["resumed"] == true {
                    " (resumed)"
                } else {
                    ""
                },
                report["run_directory"].as_str().unwrap_or("?")
            );
            for st in report["stages"].as_array().into_iter().flatten() {
                println!(
                    "  {:<6} {:<8} {}",
                    st["stage"].as_str().unwrap_or("?"),
                    st["status"].as_str().unwrap_or("?"),
                    if st["ran"] == true { "ran" } else { "reused" }
                );
                if let Some(u) = st.get("units").filter(|v| !v.is_null()) {
                    println!(
                        "         units: {} present ({} ran now, {} ignored); {} relations from {} probes",
                        u["present"], u["ran_now"], u["ignored"], st["relations_total"], st["trials_total"]
                    );
                }
                if let Some(la) = st.get("linear_algebra").filter(|v| !v.is_null()) {
                    println!("         linear algebra: {}", linear_algebra_summary(la));
                }
                if let Some(v) = st.get("vs_rho").filter(|v| !v.is_null()) {
                    println!(
                        "         vs rho: descent {:.4}s/target, amortised {:.4}s/target, rho {:.4}s/target ({} of {} rho-verified); charged ratio {:.1}x, amortised {:.2}x; charged crossover {}",
                        v["ic"]["descent_seconds_per_target"].as_f64().unwrap_or(0.0),
                        v["ic"]["amortised_seconds_per_target"].as_f64().unwrap_or(0.0),
                        v["rho"]["seconds_per_target"].as_f64().unwrap_or(0.0),
                        v["rho"]["verified"], v["targets"],
                        v["ratio"]["charged"].as_f64().unwrap_or(0.0),
                        v["ratio"]["amortised"].as_f64().unwrap_or(0.0),
                        v["verdict"]["charged_crossover"]
                    );
                }
            }
            if let Some(sol) = report.get("solutions").filter(|v| !v.is_null()) {
                println!(
                    "Solutions: {} verified of {}",
                    sol["verified"], sol["count"]
                );
            }
            if let Some(f) = report["failure"].as_str() {
                println!("Failure: {f}");
            }
        }
        Some("fixed") => {
            if report["status"] == "error" {
                println!("Fixed campaign: error");
                if let Some(stage) = report["stage"].as_str() {
                    println!("  stage: {stage}");
                }
                if let Some(message) = report["message"].as_str() {
                    println!("  message: {message}");
                }
                if let Some(hint) = report["hint"].as_str() {
                    println!("  hint: {hint}");
                }
                return;
            }
            println!(
                "Fixed campaign: {} (stage {})",
                report["status"].as_str().unwrap_or("?"),
                report["stage"].as_str().unwrap_or("?")
            );
            println!(
                "  degree {}; {} orbit columns; {} signed base points; {} solver",
                report["degree"],
                report["orbit_columns"],
                report["signed_base_points"],
                report["solver"].as_str().unwrap_or("?")
            );
            println!(
                "  relations saved: {}; attempts saved: {}; factor-base logs: {}",
                report["relations_saved"],
                report["attempts_saved"],
                if report["logs_available"].as_bool().unwrap_or(false) {
                    "available"
                } else {
                    "incomplete"
                }
            );
            if let Some(path) = report["relations_out"].as_str() {
                println!("  relation export: {path}");
            }
            for (name, target) in report["targets"].as_object().into_iter().flatten() {
                println!(
                    "  target {name}: {} (verified {})",
                    target["status"].as_str().unwrap_or("?"),
                    target["verified"]
                );
            }
        }
        Some("update") => {
            println!(
                "Update: {} (current {}, latest {})",
                report["status"].as_str().unwrap_or("?"),
                report["current"].as_str().unwrap_or("?"),
                report["latest"].as_str().unwrap_or("?")
            );
            if let Some(asset) = report["asset"].as_str() {
                println!("  asset: {asset}");
            }
            if let Some(dir) = report["install_dir"].as_str() {
                println!("  install directory: {dir}");
            }
            if let Some(message) = report["message"].as_str() {
                println!("  {message}");
            }
        }
        Some("boundary") => {
            println!(
                "Boundary ledger: {}; {} instances, all verified: {}; {:.1} s",
                report["status"],
                report["ledger"]["instances"]
                    .as_array()
                    .map_or(0, |a| a.len()),
                report["all_verified"],
                report["elapsed_seconds"].as_f64().unwrap_or(0.0)
            );
            println!("Unit: {}", report["ledger"]["unit"].as_str().unwrap_or("?"));
            println!();
            println!("{}", report["markdown"].as_str().unwrap_or(""));
            if let Some(o) = report.get("oracle_pricing").filter(|v| !v.is_null()) {
                println!(
                    "Oracle pricing: {} cells, all oracles agree: {}",
                    o["cells"].as_array().map_or(0, |a| a.len()),
                    o["all_agree"]
                );
                println!("{}", o["markdown"].as_str().unwrap_or(""));
            }
        }
        Some("corpus") => {
            println!(
                "Corpus: {} instances (n = {}, l = {}); {} files written",
                report["instances"].as_array().map_or(0, |a| a.len()),
                report["config"]["n"],
                report["config"]["l"],
                report["written"].as_array().map_or(0, |a| a.len())
            );
            for inst in report["instances"].as_array().into_iter().flatten() {
                println!(
                    "  {:<16} sat={:<5} xor: {} vars {} clauses {} rows; cnf: {} vars {} clauses; anf: {} eqs",
                    inst["name"].as_str().unwrap_or("?"),
                    inst["satisfiable"],
                    inst["dimacs_xor"]["variables"],
                    inst["dimacs_xor"]["clauses"],
                    inst["dimacs_xor"]["xor_rows"],
                    inst["dimacs_cnf"]["variables"],
                    inst["dimacs_cnf"]["clauses"],
                    inst["anf"]["equations"]
                );
            }
        }
        Some("rho") => {
            println!(
                "Rho references: {}; {} instances, all verified: {}",
                report["status"],
                report["instances"].as_array().map_or(0, |a| a.len()),
                report["all_verified"]
            );
        }
        Some("rho-batch") => {
            println!(
                "Batch rho: {}; {} curves, all verified: {}",
                report["status"],
                report["curves"].as_array().map_or(0, |a| a.len()),
                report["all_verified"]
            );
        }
        Some("rho-reprice") => {
            println!(
                "Re-priced {}: {}; the frozen walk reproduced on every recorded seed: {}",
                report["source"].as_str().unwrap_or("?"),
                report["status"],
                report["identity"]["all_reproduced"]
            );
        }
        Some("error") => {
            eprintln!(
                "ic: {}",
                report["message"].as_str().unwrap_or("operation failed")
            );
        }
        Some("list") => {
            for name in params::names() {
                println!("{name}");
            }
        }
        Some("prime-orbit") => {
            println!(
                "Prime-orbit IC: {} ({}, {}-bit scaled field)",
                report["status"].as_str().unwrap_or("?"),
                report["curve_type"].as_str().unwrap_or("?"),
                report["instance"]["field_bits"]
            );
            println!(
                "  relation walk: {} coordinates, {} lane(s); {} relations in {} rounds",
                report["configuration"]["relation_coordinates"],
                report["configuration"]["relation_lanes"],
                report["logs"]["relations"],
                report["logs"]["collection_rounds"]
            );
            println!(
                "  target: expected {}; recovered {}; verified {}",
                report["result"]["expected"],
                report["result"]["recovered"],
                report["result"]["verified"]
            );
        }
        Some("prime") => {
            let r = &report["report"];
            let f = |k: &str| r[k].as_f64().unwrap_or(f64::NAN);
            println!(
                "Small-x factor base on {}\n  base: {} abscissae ({} points), x up to {}\n  pair sums: {} ({} distinct, {} collisions); group order 2^{:.2}",
                r["curve"].as_str().unwrap_or("?"),
                r["base_abscissae"],
                r["base_points"],
                r["largest_small_x"],
                r["sums"],
                r["distinct_sums"],
                r["collisions"],
                f("order_bits")
            );
            println!(
                "  yield per trial, exact: 2^{:.2} ({:.3e}); collision-free model: 2^{:.2}",
                f("exact_yield_log2"),
                f("exact_yield"),
                f("model_yield_log2")
            );
            println!(
                "  expected trials per relation 2^{:.2}; for {} relations 2^{:.2}; rho 2^{:.2} group operations",
                f("expected_trials_log2"),
                r["base_abscissae"].as_u64().unwrap_or(0) + 1,
                f("trials_for_full_system_log2"),
                f("rho_log2")
            );
            let ci = &r["mc_ci95"];
            println!(
                "  Monte Carlo: {} hits in {} trials (rate {:.3e}, 95% [{:.2e}, {:.2e}]), {} recovered; {:.2} us per trial",
                r["mc_hits"],
                r["mc_trials"],
                f("mc_rate"),
                ci[0].as_f64().unwrap_or(f64::NAN),
                ci[1].as_f64().unwrap_or(f64::NAN),
                r["mc_hits_verified"],
                r["timing_ms"]["us_per_trial_wall"].as_f64().unwrap_or(f64::NAN)
            );
            println!(
                "  planted controls: {}/{} detected, {}/{} recovered",
                r["controls_detected"], r["controls"], r["controls_recovered"], r["controls"]
            );
        }
        Some("summation-gb") => summation_gb::display(report),
        Some("summation-roots") => {
            println!(
                "Summation roots: {} ({})",
                report["status"].as_str().unwrap_or("?"),
                report["mode"].as_str().unwrap_or("?")
            );
            match report["mode"].as_str() {
                Some("all") => println!(
                    "  {} finite roots ({} distinct); infinity multiplicity {}",
                    report["counts"]["finite_roots_with_multiplicity"],
                    report["counts"]["distinct_finite_roots"],
                    report["counts"]["infinity_multiplicity"]
                ),
                Some("one") => println!(
                    "  sign mask {}; root {}",
                    report["certificate"]["sign_mask"], report["root"]
                ),
                Some("target") => println!(
                    "  found {}; left {} states; right {} stored of {} signed states; match {}",
                    report["search"]["found"],
                    report["search"]["left_states"],
                    report["search"]["right_stored_states"],
                    report["search"]["right_signed_states"],
                    report["match"]
                ),
                _ => {}
            }
        }
        Some("large-prime") => {
            println!(
                "Large-prime IC: {}; imported {} families",
                report["status"],
                report["battery"].as_array().map_or(0, |v| v.len())
            );
            if let Some(run) = report.get("run").filter(|v| !v.is_null()) {
                println!(
                    "  {}: recovered {}; expected {}; fast {}; independent {}",
                    run["family"],
                    run["report"]["recovered"],
                    run["expected"],
                    run["report"]["verified_fast"],
                    run["report"]["verified_independent"]
                );
                println!(
                    "  trials {}; accepted {}; LP histogram {}",
                    run["report"]["counters"]["trials"],
                    run["report"]["counters"]["accepted_relations"],
                    run["report"]["counters"]["relation_histogram"]
                );
            }
        }
        _ => println!("{}", serde_json::to_string_pretty(report).unwrap()),
    }
}
fn main() -> ExitCode {
    let cli = Cli::parse();
    match crypto_lib::cryptanalysis::gpu_offload::GpuMode::parse(&cli.gpu) {
        Ok(mode) => crypto_lib::cryptanalysis::gpu_offload::set_mode(mode),
        Err(message) => {
            eprintln!("ic: {message}");
            return ExitCode::FAILURE;
        }
    }
    // Generated parameters stay directly importable even with a global -v.
    progress::init(
        if cli.json || matches!(cli.command, Some(Action::Generate(_))) {
            0
        } else {
            cli.verbose
        },
    );
    progress::line(format_args!(
        "startup: capturing executable and source provenance"
    ));
    // Before any work: the binary that is about to run (on a worker
    // thread the report joins later), and the commit it was built from.
    // See `BINARY_HASH`.
    start_binary_hash();
    let _ = git_commit();
    if let Some(path) = &cli.out {
        if std::fs::symlink_metadata(path).is_ok() {
            eprintln!("ic: output already exists: {}", path.display());
            return ExitCode::FAILURE;
        }
    }
    let mut publication_store = if let Some(name) = &cli.store_name {
        if let Err(error) = crypto_lib::store::index::validate_name(name) {
            eprintln!("ic: invalid store name: {error}");
            return ExitCode::FAILURE;
        }
        match crypto_lib::store::Store::open_default() {
            Ok(store) => {
                if let Err(error) = store.remote() {
                    eprintln!("ic: {error}");
                    return ExitCode::FAILURE;
                }
                if store.index.get(name).is_some() {
                    eprintln!("ic: store name already exists: {name}");
                    return ExitCode::FAILURE;
                }
                Some(store)
            }
            Err(error) => {
                eprintln!("ic: cannot open artifact store: {error}");
                return ExitCode::FAILURE;
            }
        }
    } else {
        None
    };
    let mut report = match execute(&cli) {
        Ok(v) => v,
        Err(message) => {
            json!({"schema_version":1,"operation":"error","status":"error","message":message})
        }
    };
    // Generated parameter documents remain directly importable under their strict schema.
    if report.get("operation").is_some() {
        report["software"] = json!({"version":VERSION,"os":std::env::consts::OS,
            "arch":std::env::consts::ARCH,"binary_blake3":binary_hash(),"git_commit":git_commit(),
            "git_dirty":crypto_lib::build_provenance::git_dirty(),
            "git_commit_source":crypto_lib::build_provenance::source()});
        if let Some(gpu) = crypto_lib::cryptanalysis::gpu_offload::report() {
            report["gpu"] = gpu;
        }
    }
    let success = matches!(
        report["status"].as_str(),
        Some(
            "complete"
                | "checks_passed"
                | "stopped"
                | "up_to_date"
                | "update_available"
                | "installed"
                | "dry_run"
                | "cancelled"
        )
    ) || report.get("operation").is_none();
    let text = serde_json::to_string_pretty(&report).expect("JSON serializable");
    if let Some(path) = &cli.out {
        progress::line(format_args!("report: writing {}", path.display()));
        let result = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .and_then(|mut f| {
                f.write_all(text.as_bytes())?;
                f.write_all(b"\n")?;
                f.sync_all()
            });
        if let Err(error) = result {
            eprintln!("ic: could not create report {}: {error}", path.display());
            return ExitCode::FAILURE;
        }
    }
    if let (Some(name), Some(path), Some(store)) =
        (&cli.store_name, &cli.out, &mut publication_store)
    {
        let meta = crypto_lib::store::PushMeta {
            description: format!(
                "ic {} report",
                report["operation"].as_str().unwrap_or("run")
            ),
            provenance: format!(
                "ic CLI, git commit {}",
                git_commit().as_deref().unwrap_or("unknown")
            ),
            ..Default::default()
        };
        match store.push(name, path, meta) {
            Ok(published) => eprintln!(
                "ic: published store:{name} sha256:{} bytes={} uploaded={}",
                published.sha256, published.bytes, published.uploaded
            ),
            Err(error) => {
                eprintln!("ic: could not publish report {}: {error}", path.display());
                return ExitCode::FAILURE;
            }
        }
    }
    if cli.json || report.get("operation").is_none() {
        println!("{text}");
    } else {
        display(&report);
        if let Some(path) = &cli.out {
            println!("Report saved: {}", path.display());
        }
    }
    if success {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prime_orbit_parses_the_jacobian_relation_mode() {
        let cli = Cli::try_parse_from([
            "ic",
            "prime-orbit",
            "--type",
            "j0",
            "--bits",
            "20",
            "--relation-coordinates",
            "jacobian",
            "--no-rho",
        ])
        .unwrap();
        let Some(Action::PrimeOrbit(args)) = cli.command else {
            panic!("prime-orbit did not select its action");
        };
        assert_eq!(args.curve_type, Some(prime_orbit::TypeArg::J0));
        assert_eq!(
            args.relation_coordinates,
            prime_orbit::RelationCoordinatesArg::Jacobian
        );
        assert!(args.no_rho);
    }

    #[test]
    fn summation_roots_parses_product_tree_all_mode() {
        let cli = Cli::try_parse_from([
            "ic",
            "summation-roots",
            "--p",
            "1009",
            "--a",
            "2",
            "--b",
            "3",
            "--x",
            "0,1,2",
            "--coefficients",
            "--coefficient-method",
            "product-tree",
        ])
        .unwrap();
        let Some(Action::SummationRoots(args)) = cli.command else {
            panic!("summation-roots did not select its action");
        };
        assert_eq!(args.xs, [0, 1, 2]);
        assert!(args.coefficients);
        assert_eq!(
            args.coefficient_method,
            summation_roots::Coefficients::ProductTree
        );
    }

    #[test]
    fn every_listed_curve_is_inspectable() {
        for name in params::names() {
            params::named(name).unwrap_or_else(|error| panic!("{name}: {error}"));
        }
    }

    /// The old implementation, read in 64 KiB buffers: the reference the
    /// mmap version must equal byte for byte, so the receipt's value is
    /// unchanged by the move to a worker thread.
    fn read_loop_hash(path: &std::path::Path) -> Option<String> {
        let mut file = File::open(path).ok()?;
        let mut hasher = blake3::Hasher::new();
        let mut buffer = [0u8; 65536];
        loop {
            let n = file.read(&mut buffer).ok()?;
            if n == 0 {
                break;
            }
            hasher.update(&buffer[..n]);
        }
        Some(hasher.finalize().to_hex().to_string())
    }

    #[test]
    fn the_mmap_hash_equals_the_read_loop_hash() {
        // `compute_binary_hash` hashes `current_exe`; under the test
        // harness that is this binary — the same file both ways.
        let path = std::env::current_exe().expect("current exe");
        let mmap_hash = compute_binary_hash().expect("mmap hash");
        let reference = read_loop_hash(&path).expect("read-loop hash");
        assert_eq!(mmap_hash, reference, "the receipt's value must not move");
    }

    #[test]
    fn the_worker_receipt_matches_a_synchronous_hash() {
        start_binary_hash();
        let async_hash = binary_hash().expect("worker hash");
        let sync_hash = compute_binary_hash().expect("sync hash");
        assert_eq!(async_hash, sync_hash);
    }
}

// Keep the CLI's complete external contract suites available to a selected
// binary test target. Cargo integration-test mode also builds unrelated bins.
#[cfg(all(test, feature = "ic-cli-contracts"))]
#[path = "../../tests/ic_framework.rs"]
mod cli_framework_contract_tests;

#[cfg(all(test, feature = "ic-cli-contracts"))]
#[path = "../../tests/ic_progress.rs"]
mod cli_progress_contract_tests;

#[cfg(all(test, feature = "ic-cli-contracts"))]
#[path = "../../tests/ic_tensor.rs"]
mod cli_tensor_contract_tests;

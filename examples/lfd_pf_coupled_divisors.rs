//! Reproducible driver for `LFD-PF-COUPLED-DIVISORS`.
//!
//! `attempt` is the fail-closed worker. `run` launches every attempt in a
//! fresh copy of this binary so `RUSAGE_SELF.ru_maxrss` is per attempt. The
//! parent writes one JSONL row immediately after every child, including
//! failures. `analyse` charges all retries and computes rank over the prime
//! subgroup order. `export-msolve` emits the exact same polynomial ideal for
//! an external solver control.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::process::Command as ProcessCommand;
use std::time::{Duration, Instant};

use clap::{Args, Parser, Subcommand};
use crypto_lib::cryptanalysis::coupled_divisors_bench::{
    build_system, canonical_relation, factor_base, factor_base_sha256, generator, natural_target,
    planted_target, rank_mod_prime, solve_attempt, verified_prime_order_curve, Arm, AttemptOutcome,
};
use crypto_lib::cryptanalysis::f4_fp::{F4ResourceLimits, Poly};
use crypto_lib::cryptanalysis::ic_boundary::{CountedGroup, GroupOps, PrimeCurve, PrimePoint};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};

const PROTOCOL_ID: &str = "lfd-pf-coupled-divisors-pilot-v1";
const RAW_SCHEMA: &str = "lfd-pf-coupled-attempt/v1";
const CHILD_SCHEMA: &str = "lfd-pf-coupled-child/v1";

#[derive(Parser)]
#[command(about = "Matched coupled-residual-divisor experiment")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Print the frozen curve panel, bases, and external-tool availability.
    Inventory,
    /// Development-only search for very small prime-order calibration curves.
    Discover {
        #[arg(long, default_value_t = 127)]
        max_p: u64,
    },
    /// Solve and verify one attempt; intended to be invoked by `run`.
    Attempt(AttemptArgs),
    /// Execute the interleaved matched panel and append one durable JSONL row per child.
    Run(RunArgs),
    /// Aggregate JSONL, including all failed attempts and charged retries.
    Analyse(AnalyseArgs),
    /// Recompute the frozen stream, signed relations, canonical rows, and rank decisions.
    VerifyRaw(VerifyRawArgs),
    /// Export one byte-identical system in msolve's native input grammar.
    ExportMsolve(ExportArgs),
}

#[derive(Clone, Args)]
struct BudgetArgs {
    #[arg(long, default_value_t = 250)]
    timeout_ms: u64,
    #[arg(long, default_value_t = 8)]
    max_degree: u32,
    #[arg(long, default_value_t = 100_000)]
    max_pairs: usize,
    #[arg(long, default_value_t = 250_000)]
    max_symbolic_monomials: usize,
    #[arg(long, default_value_t = 100_000_000)]
    max_matrix_entries: usize,
}

impl BudgetArgs {
    fn limits(&self) -> F4ResourceLimits {
        F4ResourceLimits {
            max_pairs: self.max_pairs,
            max_symbolic_monomials: self.max_symbolic_monomials,
            max_matrix_entries: self.max_matrix_entries,
        }
    }
}

#[derive(Args)]
struct AttemptArgs {
    #[arg(long)]
    p: u64,
    #[arg(long)]
    b: u64,
    #[arg(long)]
    base_size: usize,
    #[arg(long)]
    target_x: u64,
    #[arg(long)]
    target_y: u64,
    #[arg(long)]
    arm: String,
    #[arg(long)]
    slice_seed: u64,
    #[command(flatten)]
    budget: BudgetArgs,
}

#[derive(Args)]
struct RunArgs {
    #[arg(long)]
    out: PathBuf,
    #[arg(long)]
    protocol: PathBuf,
    #[arg(long, default_value = "pilot-20261202")]
    run_id: String,
    #[arg(long, default_value = "pilot")]
    panel: String,
    #[arg(long, default_value_t = 8)]
    targets_per_kind: usize,
    #[arg(long, default_value_t = 3)]
    slice_retries: usize,
    #[arg(long, default_value_t = 0x4c46_4450_4643_4431)]
    master_seed: u64,
    #[arg(long, default_value = "local-isolated-l0")]
    measurement_class: String,
    #[arg(long)]
    allow_dirty: bool,
    #[command(flatten)]
    budget: BudgetArgs,
}

#[derive(Args)]
struct AnalyseArgs {
    #[arg(long)]
    input: PathBuf,
    #[arg(long)]
    out: PathBuf,
    /// The prospectively frozen protocol that the raw rows claim to implement.
    #[arg(long)]
    protocol: PathBuf,
    /// Independent Isolab receipt binding the raw bytes to an L2 Job/Pod.
    #[arg(long)]
    l2_admission: Option<PathBuf>,
    /// Same-input external-solver transcript and verification receipt.
    #[arg(long)]
    external_control: Option<PathBuf>,
    #[arg(long, default_value_t = 2_000)]
    bootstrap_repetitions: usize,
}

#[derive(Args)]
struct VerifyRawArgs {
    #[arg(long)]
    input: PathBuf,
    #[arg(long)]
    out: PathBuf,
    #[arg(long)]
    protocol: PathBuf,
    /// Optional independent Job/Pod receipt; relation replay does not depend on it.
    #[arg(long)]
    l2_admission: Option<PathBuf>,
}

#[derive(Args)]
struct ExportArgs {
    #[arg(long)]
    p: u64,
    #[arg(long)]
    b: u64,
    #[arg(long)]
    base_size: usize,
    #[arg(long)]
    target_x: u64,
    #[arg(long)]
    target_y: u64,
    #[arg(long)]
    arm: String,
    #[arg(long, default_value_t = 0)]
    slice_seed: u64,
    #[arg(long)]
    out: PathBuf,
}

#[derive(Clone, Copy)]
struct CurveSpec {
    p: u64,
    b: u64,
    order: u64,
    base_size: usize,
}

const PANEL: [CurveSpec; 9] = [
    CurveSpec {
        p: 127,
        b: 5,
        order: 127,
        base_size: 5,
    },
    CurveSpec {
        p: 127,
        b: 23,
        order: 127,
        base_size: 5,
    },
    CurveSpec {
        p: 127,
        b: 57,
        order: 109,
        base_size: 5,
    },
    CurveSpec {
        p: 769,
        b: 4,
        order: 739,
        base_size: 5,
    },
    CurveSpec {
        p: 769,
        b: 9,
        order: 719,
        base_size: 5,
    },
    CurveSpec {
        p: 769,
        b: 45,
        order: 809,
        base_size: 5,
    },
    CurveSpec {
        p: 12_289,
        b: 15,
        order: 12_329,
        base_size: 7,
    },
    CurveSpec {
        p: 12_289,
        b: 21,
        order: 12_491,
        base_size: 7,
    },
    CurveSpec {
        p: 12_289,
        b: 28,
        order: 12_373,
        base_size: 7,
    },
];

#[derive(Clone, Debug, Deserialize, Serialize)]
struct ChildPayload {
    schema: String,
    outcome: AttemptOutcome,
    peak_rss_kib: Option<u64>,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
struct Provenance {
    protocol_id: String,
    /// Canonical protocol hash excluding the freeze block.
    protocol_sha256: String,
    /// Hash of the complete frozen file, retained to detect file substitution.
    protocol_file_sha256: String,
    run_id: String,
    source_commit: String,
    git_dirty_at_start: bool,
    binary_sha256: String,
    rustc_version: String,
    hostname: String,
    cpu_model: String,
    logical_cpus: usize,
    measurement_class: String,
    solver: String,
    term_order: String,
    field_constraints: String,
}

#[derive(Clone)]
struct FrozenRunConfig {
    canonical_sha256: String,
    file_sha256: String,
    instrument_commit: String,
    master_seed: u64,
    targets_per_kind: usize,
    slice_retries: usize,
    timeout_ms: u64,
    max_degree: u32,
    limits: F4ResourceLimits,
    curves: BTreeMap<(u64, u64), (u64, usize)>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct L2AdmissionReceipt {
    schema: String,
    admitted: bool,
    isolation_profile: String,
    node_pool: String,
    cpu_isolation: String,
    measurement_toleration: String,
    resource_requests_equal_limits: bool,
    cpu: usize,
    memory: String,
    instance_type: String,
    retries: usize,
    pod_exit_code: i32,
    source_commit: String,
    protocol_sha256: String,
    binary_sha256: String,
    raw_sha256: String,
    image_digest: String,
    request_sha256: String,
    manifest_sha256: String,
    job_uid: String,
    pod_uid: String,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct ExternalControlReceipt {
    schema: String,
    verified: bool,
    solver: String,
    source_commit: String,
    protocol_sha256: String,
    binary_sha256: String,
    raw_sha256: String,
    systems_checked: usize,
    same_input_hashes_verified: bool,
    failures: usize,
    transcript_sha256: String,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct CurveRecord {
    p: u64,
    a: u64,
    b: u64,
    subgroup_order: u64,
    generator: [u64; 2],
    factor_base: Vec<[u64; 2]>,
    factor_base_sha256: String,
    preprocessing_total_ns: u64,
    preprocessing_allocated_ns: u64,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct TargetRecord {
    kind: String,
    index: usize,
    column: usize,
    point: [u64; 2],
    stream_seed: u64,
    coefficient: i64,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct AttemptRecord {
    attempt_id: String,
    scheduled_label: String,
    arm: Arm,
    aa_replica: bool,
    schedule_position: usize,
    retry_index: usize,
    retry_limit: usize,
    slice_seed: u64,
    timeout_ms: u64,
    max_degree: u32,
    limits: F4ResourceLimits,
}

#[derive(Clone, Debug, Default, Deserialize, Serialize)]
struct Adjudication {
    child_wall_ns: u64,
    child_exit_success: bool,
    child_stderr: Option<String>,
    canonical_relation: Option<Vec<u64>>,
    canonical_relation_sha256: Option<String>,
    duplicate: bool,
    tautology: bool,
    invalid_relation: Option<String>,
    rank_before: usize,
    rank_after: usize,
    rank_delta: usize,
    accepted_independent_relation: bool,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct RawRecord {
    schema: String,
    provenance: Provenance,
    curve: CurveRecord,
    target: TargetRecord,
    attempt: AttemptRecord,
    child_peak_rss_kib: Option<u64>,
    outcome: Option<AttemptOutcome>,
    adjudication: Adjudication,
}

#[derive(Clone, Debug, Serialize)]
struct RawReplayReceipt {
    records: usize,
    expected_target_arm_cells: usize,
    curves: usize,
    targets: usize,
    relations_replayed: usize,
    accepted_independent_relations: usize,
    rank_decisions_recomputed: usize,
    deterministic_stream_complete: bool,
}

fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

fn derived_seed(master: u64, label: &str, fields: &[u64]) -> u64 {
    let mut hash = Sha256::new();
    hash.update(b"LFD-PF-COUPLED-SEED-v1\n");
    hash.update(master.to_le_bytes());
    hash.update(label.as_bytes());
    for value in fields {
        hash.update(value.to_le_bytes());
    }
    let bytes: [u8; 8] = hash.finalize()[..8].try_into().unwrap();
    u64::from_le_bytes(bytes)
}

fn sha256_reader(mut reader: impl Read) -> Result<String, Box<dyn std::error::Error>> {
    let mut hash = Sha256::new();
    let mut buffer = [0u8; 64 * 1024];
    loop {
        let n = reader.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        hash.update(&buffer[..n]);
    }
    Ok(format!("{:x}", hash.finalize()))
}

fn sha256_file(path: &Path) -> Result<String, Box<dyn std::error::Error>> {
    sha256_reader(File::open(path)?)
}

fn sha256_serialized<T: Serialize>(value: &T) -> String {
    let mut hash = Sha256::new();
    hash.update(serde_json::to_vec(value).unwrap());
    format!("{:x}", hash.finalize())
}

fn canonical_json(value: &Value, out: &mut String) {
    match value {
        Value::Null => out.push_str("null"),
        Value::Bool(value) => out.push_str(if *value { "true" } else { "false" }),
        Value::Number(value) => out.push_str(&value.to_string()),
        Value::String(value) => out.push_str(&serde_json::to_string(value).unwrap()),
        Value::Array(values) => {
            out.push('[');
            for (index, value) in values.iter().enumerate() {
                if index != 0 {
                    out.push(',');
                }
                canonical_json(value, out);
            }
            out.push(']');
        }
        Value::Object(values) => {
            out.push('{');
            let mut entries: Vec<_> = values.iter().collect();
            entries.sort_by(|left, right| left.0.cmp(right.0));
            for (index, (key, value)) in entries.into_iter().enumerate() {
                if index != 0 {
                    out.push(',');
                }
                out.push_str(&serde_json::to_string(key).unwrap());
                out.push(':');
                canonical_json(value, out);
            }
            out.push('}');
        }
    }
}

fn canonical_sha256(value: &Value) -> String {
    let mut text = String::new();
    canonical_json(value, &mut text);
    let mut hash = Sha256::new();
    hash.update(text.as_bytes());
    format!("{:x}", hash.finalize())
}

fn value_u64(value: &Value, pointer: &str) -> Result<u64, String> {
    value
        .pointer(pointer)
        .and_then(Value::as_u64)
        .ok_or_else(|| format!("protocol {pointer} is not an unsigned integer"))
}

fn frozen_run_config(path: &Path) -> Result<FrozenRunConfig, Box<dyn std::error::Error>> {
    let bytes = std::fs::read(path)?;
    let mut protocol: Value = serde_json::from_slice(&bytes)?;
    if protocol.pointer("/schema").and_then(Value::as_str) != Some("experiment.protocol/v1")
        || protocol.pointer("/protocol_id").and_then(Value::as_str) != Some(PROTOCOL_ID)
        || protocol.pointer("/freeze/status").and_then(Value::as_str) != Some("frozen")
        || protocol
            .pointer("/freeze/filed_before_affected_data")
            .and_then(Value::as_bool)
            != Some(true)
    {
        return Err("protocol is not the prospectively frozen experiment protocol".into());
    }
    let declared_hash = protocol
        .pointer("/freeze/protocol_sha256")
        .and_then(Value::as_str)
        .ok_or("frozen protocol has no canonical hash")?
        .to_owned();
    let instrument_commit = protocol
        .pointer("/freeze/commit")
        .and_then(Value::as_str)
        .ok_or("frozen protocol has no source commit")?
        .to_owned();
    if !is_lower_hex(&instrument_commit, 40) {
        return Err("frozen protocol source commit is not a lowercase SHA-1 identity".into());
    }
    let arms = protocol
        .pointer("/arms")
        .and_then(Value::as_array)
        .ok_or("protocol arms are missing")?;
    if arms.is_empty()
        || arms.iter().any(|arm| {
            arm.pointer("/instrument/commit").and_then(Value::as_str)
                != Some(instrument_commit.as_str())
        })
    {
        return Err("not every arm pins the frozen source commit".into());
    }
    protocol
        .as_object_mut()
        .ok_or("protocol root is not an object")?
        .remove("freeze");
    let computed_hash = canonical_sha256(&protocol);
    if computed_hash != declared_hash {
        return Err(format!(
            "protocol changed after freeze: declared {declared_hash}, computed {computed_hash}"
        )
        .into());
    }
    let inputs = protocol
        .pointer("/extensions")
        .ok_or("protocol extensions are missing")?;
    let curves_json = inputs
        .pointer("/curve_panel")
        .and_then(Value::as_array)
        .ok_or("protocol curve panel is missing")?;
    let mut curves = BTreeMap::new();
    for curve in curves_json {
        let p = value_u64(curve, "/p")?;
        let b = value_u64(curve, "/b")?;
        let order = value_u64(curve, "/N")?;
        let base_size = usize::try_from(value_u64(curve, "/factor_base_size")?)?;
        if curves.insert((p, b), (order, base_size)).is_some() {
            return Err(format!("duplicate protocol curve p={p}, b={b}").into());
        }
    }
    if curves.is_empty() {
        return Err("protocol curve panel is empty".into());
    }
    let budget = inputs
        .pointer("/attempt_budget")
        .ok_or("protocol attempt budget is missing")?;
    let file_sha256 = {
        let mut hash = Sha256::new();
        hash.update(&bytes);
        format!("{:x}", hash.finalize())
    };
    let targets_per_kind = usize::try_from(value_u64(inputs, "/target_counts_per_curve/natural")?)?;
    if usize::try_from(value_u64(
        inputs,
        "/target_counts_per_curve/planted_positive_control",
    )?)? != targets_per_kind
    {
        return Err("natural and planted target counts must remain matched".into());
    }
    let slice_retries = usize::try_from(value_u64(inputs, "/slice_retries")?)?;
    if targets_per_kind == 0 || slice_retries == 0 {
        return Err("protocol target count and slice retries must be nonzero".into());
    }
    Ok(FrozenRunConfig {
        canonical_sha256: declared_hash,
        file_sha256,
        instrument_commit,
        master_seed: value_u64(inputs, "/master_seed")?,
        targets_per_kind,
        slice_retries,
        timeout_ms: value_u64(budget, "/timeout_ms")?,
        max_degree: u32::try_from(value_u64(budget, "/max_degree")?)?,
        limits: F4ResourceLimits {
            max_pairs: usize::try_from(value_u64(budget, "/max_pairs")?)?,
            max_symbolic_monomials: usize::try_from(value_u64(budget, "/max_symbolic_monomials")?)?,
            max_matrix_entries: usize::try_from(value_u64(budget, "/max_matrix_entries")?)?,
        },
        curves,
    })
}

fn command_output(program: &str, args: &[&str]) -> String {
    ProcessCommand::new(program)
        .args(args)
        .output()
        .ok()
        .filter(|output| output.status.success())
        .map(|output| String::from_utf8_lossy(&output.stdout).trim().to_owned())
        .unwrap_or_else(|| "unavailable".into())
}

fn compiled_source_commit() -> Option<&'static str> {
    option_env!("LFD_SOURCE_COMMIT")
        .map(str::trim)
        .filter(|value| is_lower_hex(value, 40))
}

fn instrument_source_commit() -> Option<String> {
    compiled_source_commit().map(str::to_owned).or_else(|| {
        let value = command_output("git", &["rev-parse", "HEAD"]);
        is_lower_hex(&value, 40).then_some(value)
    })
}

fn git_dirty() -> bool {
    ProcessCommand::new("git")
        .args(["status", "--porcelain"])
        .output()
        .map(|output| !output.status.success() || !output.stdout.is_empty())
        .unwrap_or(true)
}

fn source_dirty() -> bool {
    // Production images are built from the frozen source bundle and carry its
    // commit identity at compile time.  They intentionally have no `.git`;
    // runtime custody is instead bound by the bundle/image/receipt hashes.
    // Development builds without that identity retain the fail-closed Git
    // worktree check.
    compiled_source_commit().is_none() && git_dirty()
}

fn host_cpu_model() -> String {
    std::fs::read_to_string("/proc/cpuinfo")
        .ok()
        .and_then(|text| {
            text.lines()
                .find_map(|line| line.strip_prefix("model name\t: ").map(str::to_owned))
        })
        .unwrap_or_else(|| "unknown".into())
}

fn peak_rss_kib() -> Option<u64> {
    let mut usage = std::mem::MaybeUninit::<libc::rusage>::uninit();
    if unsafe { libc::getrusage(libc::RUSAGE_SELF, usage.as_mut_ptr()) } != 0 {
        return None;
    }
    let raw = u64::try_from(unsafe { usage.assume_init() }.ru_maxrss).ok()?;
    if cfg!(target_os = "macos") {
        Some(raw / 1024)
    } else {
        Some(raw)
    }
}

fn checked_curve(spec: CurveSpec) -> Result<(PrimeCurve, PrimePoint, Vec<PrimePoint>), String> {
    let (curve, order) = verified_prime_order_curve(spec.p, spec.b)?;
    if order != spec.order {
        return Err(format!("frozen order {} != recomputed {order}", spec.order));
    }
    let g = generator(&curve, order)?;
    let base = factor_base(&curve, spec.base_size)?;
    Ok((curve, g, base))
}

fn panel(selection: &str) -> Result<Vec<CurveSpec>, String> {
    match selection {
        "pilot" => Ok(PANEL.to_vec()),
        "smoke" => Ok(vec![PANEL[0]]),
        _ => Err(format!("unknown panel {selection:?}; use pilot or smoke")),
    }
}

fn run_attempt(args: AttemptArgs) -> Result<(), Box<dyn std::error::Error>> {
    let arm = Arm::parse(&args.arm).ok_or_else(|| format!("unknown arm {}", args.arm))?;
    let setup_started = Instant::now();
    let (curve, _) = verified_prime_order_curve(args.p, args.b)?;
    let base = factor_base(&curve, args.base_size)?;
    let target = PrimePoint::affine(args.target_x, args.target_y);
    if !curve.is_on_curve(target) || target.infinity {
        return Err("attempt target is not a finite point on the curve".into());
    }
    let setup_ns = setup_started.elapsed().as_nanos() as u64;
    let mut outcome = solve_attempt(
        &curve,
        &base,
        target,
        arm,
        args.slice_seed,
        Duration::from_millis(args.budget.timeout_ms),
        args.budget.max_degree,
        args.budget.limits(),
    );
    // Every fresh child repeats this work.  Charge it rather than hiding it
    // behind the parent's once-per-curve preprocessing allocation.
    outcome.construction_ns = outcome.construction_ns.saturating_add(setup_ns);
    println!(
        "{}",
        serde_json::to_string(&ChildPayload {
            schema: CHILD_SCHEMA.into(),
            outcome,
            peak_rss_kib: peak_rss_kib(),
        })?
    );
    Ok(())
}

fn spawn_attempt(
    executable: &Path,
    spec: CurveSpec,
    target: PrimePoint,
    arm: Arm,
    slice_seed: u64,
    budget: &BudgetArgs,
) -> (Option<ChildPayload>, u64, bool, Option<String>) {
    let started = Instant::now();
    let output = ProcessCommand::new(executable)
        .arg("attempt")
        .args(["--p", &spec.p.to_string()])
        .args(["--b", &spec.b.to_string()])
        .args(["--base-size", &spec.base_size.to_string()])
        .args(["--target-x", &target.x.to_string()])
        .args(["--target-y", &target.y.to_string()])
        .args(["--arm", arm.id()])
        .args(["--slice-seed", &slice_seed.to_string()])
        .args(["--timeout-ms", &budget.timeout_ms.to_string()])
        .args(["--max-degree", &budget.max_degree.to_string()])
        .args(["--max-pairs", &budget.max_pairs.to_string()])
        .args([
            "--max-symbolic-monomials",
            &budget.max_symbolic_monomials.to_string(),
        ])
        .args([
            "--max-matrix-entries",
            &budget.max_matrix_entries.to_string(),
        ])
        .env("F4_FP_THREAD_OPS", "1")
        .env("RAYON_NUM_THREADS", "1")
        .output();
    let child_wall_ns = started.elapsed().as_nanos() as u64;
    match output {
        Ok(output) => {
            let success = output.status.success();
            let stderr = (!output.stderr.is_empty()).then(|| {
                String::from_utf8_lossy(&output.stderr)
                    .chars()
                    .take(4096)
                    .collect()
            });
            let payload = success
                .then(|| serde_json::from_slice::<ChildPayload>(&output.stdout).ok())
                .flatten()
                .filter(|payload| payload.schema == CHILD_SCHEMA);
            (payload, child_wall_ns, success, stderr)
        }
        Err(error) => (None, child_wall_ns, false, Some(error.to_string())),
    }
}

fn shuffled_schedule(
    master: u64,
    spec: CurveSpec,
    kind: &str,
    index: usize,
) -> Vec<(String, Arm, bool)> {
    let mut out: Vec<_> = Arm::ALL
        .into_iter()
        .map(|arm| (arm.id().to_owned(), arm, false))
        .collect();
    if kind == "natural" {
        out.push(("s3-chain-aa".into(), Arm::S3Chain, true));
    }
    let kind_tag = u64::from(kind == "natural");
    let mut state = derived_seed(
        master,
        "schedule",
        &[spec.p, spec.b, kind_tag, index as u64],
    );
    for i in (1..out.len()).rev() {
        let j = splitmix64(&mut state) as usize % (i + 1);
        out.swap(i, j);
    }
    out
}

fn run_panel(args: RunArgs) -> Result<(), Box<dyn std::error::Error>> {
    if args.targets_per_kind == 0 || args.slice_retries == 0 {
        return Err("targets-per-kind and slice-retries must be nonzero".into());
    }
    let frozen = frozen_run_config(&args.protocol)?;
    if args.master_seed != frozen.master_seed
        || args.targets_per_kind != frozen.targets_per_kind
        || args.slice_retries != frozen.slice_retries
        || args.budget.timeout_ms != frozen.timeout_ms
        || args.budget.max_degree != frozen.max_degree
        || args.budget.limits() != frozen.limits
    {
        return Err("run arguments differ from the frozen protocol".into());
    }
    let dirty = source_dirty();
    if dirty && !args.allow_dirty {
        return Err(
            "refusing a measured run from a dirty worktree; use --allow-dirty only for development"
                .into(),
        );
    }
    let executable = std::env::current_exe()?;
    let source_commit = instrument_source_commit()
        .ok_or("no trusted build-time or Git source commit is available")?;
    if source_commit != frozen.instrument_commit {
        return Err(format!(
            "source commit {source_commit} differs from frozen instrument {}",
            frozen.instrument_commit
        )
        .into());
    }
    let provenance = Provenance {
        protocol_id: PROTOCOL_ID.into(),
        protocol_sha256: frozen.canonical_sha256.clone(),
        protocol_file_sha256: frozen.file_sha256.clone(),
        run_id: args.run_id.clone(),
        source_commit,
        git_dirty_at_start: dirty,
        binary_sha256: sha256_file(&executable)?,
        rustc_version: command_output("rustc", &["--version", "--verbose"]),
        hostname: std::fs::read_to_string("/etc/hostname")
            .unwrap_or_else(|_| "unknown".into())
            .trim()
            .into(),
        cpu_model: host_cpu_model(),
        logical_cpus: std::thread::available_parallelism().map(usize::from).unwrap_or(1),
        measurement_class: args.measurement_class.clone(),
        solver: "crypto_lib::cryptanalysis::f4_fp::solve_visit".into(),
        term_order: "grevlex".into(),
        field_constraints: "five oriented factor-base selectors with explicit finite domains; verifier requires distinct boundary/target x-support and squarefree pairwise-disjoint internal support".into(),
    };
    let specs = panel(&args.panel)?;
    let selected_curves: BTreeMap<_, _> = specs
        .iter()
        .map(|spec| ((spec.p, spec.b), (spec.order, spec.base_size)))
        .collect();
    if selected_curves != frozen.curves {
        return Err("compiled curve panel differs from the frozen protocol".into());
    }
    let file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&args.out)?;
    let mut writer = BufWriter::new(file);
    let mut rank_rows = BTreeMap::<String, Vec<Vec<u64>>>::new();
    let mut relation_sets = BTreeMap::<String, BTreeSet<Vec<u64>>>::new();

    for spec in specs {
        let preprocessing_started = Instant::now();
        let (curve, g, base) = checked_curve(spec)?;
        let base_hash = factor_base_sha256(&curve, spec.order, &base);
        let preprocessing_total_ns = preprocessing_started.elapsed().as_nanos() as u64;
        // Six planted arms and six natural arms plus the natural A/A arm.
        let allocations = (args.targets_per_kind * (2 * Arm::ALL.len() + 1)).max(1) as u64;
        let preprocessing_share_ns = preprocessing_total_ns.div_ceil(allocations);
        for (kind_offset, kind) in ["planted", "natural"].into_iter().enumerate() {
            for target_index in 0..args.targets_per_kind {
                let target_seed = derived_seed(
                    args.master_seed,
                    "target",
                    &[spec.p, spec.b, kind_offset as u64, target_index as u64],
                );
                let target = if kind == "planted" {
                    planted_target(&curve, &base, target_seed)
                } else {
                    natural_target(&curve, spec.order, g, target_seed)
                };
                let target_column = kind_offset * args.targets_per_kind + target_index;
                for (schedule_position, (label, arm, aa_replica)) in
                    shuffled_schedule(args.master_seed, spec, kind, target_index)
                        .into_iter()
                        .enumerate()
                {
                    let retry_limit = if arm.slices() == 0 || aa_replica {
                        1
                    } else {
                        args.slice_retries
                    };
                    for retry_index in 0..retry_limit {
                        let slice_seed = derived_seed(
                            args.master_seed,
                            "slice",
                            &[
                                spec.p,
                                spec.b,
                                kind_offset as u64,
                                target_index as u64,
                                arm as u64,
                                u64::from(aa_replica),
                                retry_index as u64,
                            ],
                        );
                        let attempt_id = format!(
                            "{}-p{}-b{}-{}-{:03}-{}-r{}",
                            args.run_id, spec.p, spec.b, kind, target_index, label, retry_index
                        );
                        let (payload, child_wall_ns, child_exit_success, child_stderr) =
                            spawn_attempt(&executable, spec, target, arm, slice_seed, &args.budget);
                        let key = format!("{}:{}:{}", spec.p, spec.b, label);
                        let rows = rank_rows.entry(key.clone()).or_default();
                        let set = relation_sets.entry(key).or_default();
                        let rank_before = rank_mod_prime(rows, spec.order);
                        let mut adjudication = Adjudication {
                            child_wall_ns,
                            child_exit_success,
                            child_stderr,
                            rank_before,
                            rank_after: rank_before,
                            ..Adjudication::default()
                        };
                        if let Some(local) = payload
                            .as_ref()
                            .and_then(|payload| payload.outcome.relation.as_ref())
                        {
                            if local.len() != spec.base_size + 1 {
                                adjudication.invalid_relation = Some(format!(
                                    "local relation length {} != {}",
                                    local.len(),
                                    spec.base_size + 1
                                ));
                            } else if local[spec.base_size] != 1 {
                                adjudication.invalid_relation = Some(format!(
                                    "target coefficient {} != 1",
                                    local[spec.base_size]
                                ));
                            } else {
                                let mut expanded =
                                    vec![0i64; spec.base_size + 2 * args.targets_per_kind];
                                expanded[..spec.base_size]
                                    .copy_from_slice(&local[..spec.base_size]);
                                expanded[spec.base_size + target_column] = local[spec.base_size];
                                if let Some(canonical) = canonical_relation(expanded, spec.order) {
                                    adjudication.tautology = canonical[spec.base_size..]
                                        .iter()
                                        .all(|coefficient| *coefficient == 0);
                                    adjudication.duplicate = set.contains(&canonical);
                                    adjudication.canonical_relation_sha256 =
                                        Some(sha256_serialized(&canonical));
                                    adjudication.canonical_relation = Some(canonical.clone());
                                    if !adjudication.tautology && !adjudication.duplicate {
                                        let mut prospective = rows.clone();
                                        prospective.push(canonical.clone());
                                        let rank_after = rank_mod_prime(&prospective, spec.order);
                                        adjudication.rank_after = rank_after;
                                        adjudication.rank_delta = rank_after - rank_before;
                                        if rank_after > rank_before {
                                            rows.push(canonical.clone());
                                            set.insert(canonical);
                                            adjudication.accepted_independent_relation = true;
                                        }
                                    }
                                } else {
                                    adjudication.invalid_relation = Some("zero relation".into());
                                }
                            }
                        }
                        let record = RawRecord {
                            schema: RAW_SCHEMA.into(),
                            provenance: provenance.clone(),
                            curve: CurveRecord {
                                p: curve.p,
                                a: curve.a,
                                b: curve.b,
                                subgroup_order: spec.order,
                                generator: [g.x, g.y],
                                factor_base: base.iter().map(|point| [point.x, point.y]).collect(),
                                factor_base_sha256: base_hash.clone(),
                                preprocessing_total_ns,
                                preprocessing_allocated_ns: if retry_index == 0 {
                                    preprocessing_share_ns
                                } else {
                                    0
                                },
                            },
                            target: TargetRecord {
                                kind: kind.into(),
                                index: target_index,
                                column: target_column,
                                point: [target.x, target.y],
                                stream_seed: target_seed,
                                coefficient: 1,
                            },
                            attempt: AttemptRecord {
                                attempt_id,
                                scheduled_label: label.clone(),
                                arm,
                                aa_replica,
                                schedule_position,
                                retry_index,
                                retry_limit,
                                slice_seed,
                                timeout_ms: args.budget.timeout_ms,
                                max_degree: args.budget.max_degree,
                                limits: args.budget.limits(),
                            },
                            child_peak_rss_kib: payload.as_ref().and_then(|p| p.peak_rss_kib),
                            outcome: payload.map(|p| p.outcome),
                            adjudication,
                        };
                        serde_json::to_writer(&mut writer, &record)?;
                        writer.write_all(b"\n")?;
                        writer.flush()?;
                        if let Some(reason) = &record.adjudication.invalid_relation {
                            return Err(format!(
                                "{} produced an invalid relation: {reason}",
                                record.attempt.attempt_id
                            )
                            .into());
                        }
                        if record.adjudication.accepted_independent_relation {
                            break;
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

fn render_msolve(names: &[String], p: u64, equations: &[Poly]) -> String {
    let mut text = format!("{}\n{p}\n", names.join(","));
    for (equation_index, equation) in equations.iter().enumerate() {
        let mut terms = Vec::new();
        for (powers, coefficient) in equation {
            if *coefficient == 0 {
                continue;
            }
            let mut factors = vec![coefficient.to_string()];
            for (index, exponent) in powers.iter().copied().enumerate() {
                match exponent {
                    0 => {}
                    1 => factors.push(names[index].clone()),
                    _ => factors.push(format!("{}^{exponent}", names[index])),
                }
            }
            terms.push(factors.join("*"));
        }
        text.push_str(&if terms.is_empty() {
            "0".into()
        } else {
            terms.join("+")
        });
        text.push_str(if equation_index + 1 == equations.len() {
            "\n"
        } else {
            ",\n"
        });
    }
    text
}

fn export_msolve(args: ExportArgs) -> Result<(), Box<dyn std::error::Error>> {
    let arm = Arm::parse(&args.arm).ok_or_else(|| format!("unknown arm {}", args.arm))?;
    let (curve, _) = verified_prime_order_curve(args.p, args.b)?;
    let base = factor_base(&curve, args.base_size)?;
    let target = PrimePoint::affine(args.target_x, args.target_y);
    let system = build_system(&curve, &base, target, arm, args.slice_seed)?;
    std::fs::write(
        &args.out,
        render_msolve(&system.names, system.p, &system.equations),
    )?;
    Ok(())
}

#[derive(Default)]
struct Aggregate {
    attempts: usize,
    target_keys: BTreeSet<String>,
    accepted_target_keys: BTreeSet<String>,
    rank: usize,
    charged_ns: u128,
    preprocessing_ns: u128,
    child_wall_ns: u128,
    construction_ns: u128,
    solver_ns: u128,
    verification_ns: u128,
    field_ops: u128,
    root_muls: u128,
    domain_muls: u128,
    timeouts: usize,
    resource_stops: usize,
    child_errors: usize,
    invalid_relations: usize,
    duplicates: usize,
    verification_rejections: usize,
    max_peak_rss_kib: u64,
    max_processed_degree: u32,
    max_rows: usize,
    max_columns: usize,
    max_nonzeros: usize,
}

impl Aggregate {
    fn counted_work(&self) -> u128 {
        self.field_ops
            .saturating_add(self.root_muls)
            .saturating_add(self.domain_muls)
    }
}

fn charged_ns(record: &RawRecord) -> u128 {
    let preprocessing = u128::from(record.curve.preprocessing_allocated_ns);
    let cap = u128::from(record.attempt.timeout_ms) * 1_000_000;
    match &record.outcome {
        Some(outcome) => {
            let solver = if outcome.timed_out {
                u128::from(outcome.solver_ns).max(cap)
            } else {
                u128::from(outcome.solver_ns)
            };
            let accounted_child =
                u128::from(outcome.construction_ns) + solver + u128::from(outcome.verification_ns);
            // The fresh-process wall also contains startup, argument parsing,
            // serialization, and glue.  Charge the larger total rather than
            // hiding that real work or double-counting overlapping intervals.
            preprocessing + accounted_child.max(u128::from(record.adjudication.child_wall_ns))
        }
        None => preprocessing + u128::from(record.adjudication.child_wall_ns).max(cap),
    }
}

fn aggregate(records: &[&RawRecord]) -> Aggregate {
    let mut out = Aggregate::default();
    for record in records {
        let target_key = format!(
            "{}:{}:{}:{}",
            record.curve.p, record.curve.b, record.target.kind, record.target.index
        );
        out.attempts += 1;
        out.target_keys.insert(target_key.clone());
        out.rank += record.adjudication.rank_delta;
        if record.adjudication.accepted_independent_relation {
            out.accepted_target_keys.insert(target_key);
        }
        out.charged_ns += charged_ns(record);
        out.preprocessing_ns += u128::from(record.curve.preprocessing_allocated_ns);
        out.child_wall_ns += u128::from(record.adjudication.child_wall_ns);
        out.invalid_relations += usize::from(record.adjudication.invalid_relation.is_some());
        out.duplicates += usize::from(record.adjudication.duplicate);
        out.child_errors += usize::from(record.outcome.is_none());
        out.max_peak_rss_kib = out
            .max_peak_rss_kib
            .max(record.child_peak_rss_kib.unwrap_or(0));
        if let Some(outcome) = &record.outcome {
            out.construction_ns += u128::from(outcome.construction_ns);
            out.solver_ns += u128::from(outcome.solver_ns);
            out.verification_ns += u128::from(outcome.verification_ns);
            out.field_ops += u128::from(outcome.field_operations);
            out.root_muls += u128::from(outcome.root_field_multiplications);
            out.domain_muls += u128::from(outcome.domain_field_multiplications);
            out.verification_rejections += outcome.verification_rejections;
            out.timeouts += usize::from(outcome.timed_out);
            out.resource_stops += usize::from(outcome.resource_limit.is_some());
            out.max_processed_degree = out
                .max_processed_degree
                .max(outcome.actual_max_processed_degree);
            out.max_rows = out.max_rows.max(outcome.max_rows);
            out.max_columns = out.max_columns.max(outcome.max_columns);
            out.max_nonzeros = out.max_nonzeros.max(outcome.max_nonzeros);
        }
    }
    out
}

fn aggregate_json(aggregate: &Aggregate) -> serde_json::Value {
    let rank = aggregate.rank as f64;
    json!({
        "attempts": aggregate.attempts,
        "targets": aggregate.target_keys.len(),
        "successful_targets": aggregate.accepted_target_keys.len(),
        "success_rate": if aggregate.target_keys.is_empty() { None } else { Some(aggregate.accepted_target_keys.len() as f64 / aggregate.target_keys.len() as f64) },
        "independent_rank_mod_n": aggregate.rank,
        "charged_total_ns": aggregate.charged_ns.to_string(),
        "charged_ns_per_independent_relation": (aggregate.rank != 0).then_some(aggregate.charged_ns as f64 / rank),
        "preprocessing_allocated_total_ns": aggregate.preprocessing_ns.to_string(),
        "preprocessing_allocated_ns_per_relation": (aggregate.rank != 0).then_some(aggregate.preprocessing_ns as f64 / rank),
        "child_wall_total_ns": aggregate.child_wall_ns.to_string(),
        "child_wall_ns_per_independent_relation": (aggregate.rank != 0).then_some(aggregate.child_wall_ns as f64 / rank),
        "construction_total_ns": aggregate.construction_ns.to_string(),
        "construction_ns_per_relation": (aggregate.rank != 0).then_some(aggregate.construction_ns as f64 / rank),
        "solver_total_ns": aggregate.solver_ns.to_string(),
        "solver_ns_per_relation": (aggregate.rank != 0).then_some(aggregate.solver_ns as f64 / rank),
        "verification_total_ns": aggregate.verification_ns.to_string(),
        "verification_ns_per_relation": (aggregate.rank != 0).then_some(aggregate.verification_ns as f64 / rank),
        "solver_field_operations": aggregate.field_ops.to_string(),
        "solver_field_operations_per_relation": (aggregate.rank != 0).then_some(aggregate.field_ops as f64 / rank),
        "root_field_multiplications": aggregate.root_muls.to_string(),
        "domain_field_multiplications": aggregate.domain_muls.to_string(),
        "counted_field_work": aggregate.counted_work().to_string(),
        "counted_field_work_per_relation": (aggregate.rank != 0).then_some(aggregate.counted_work() as f64 / rank),
        "timeouts": aggregate.timeouts,
        "resource_stops": aggregate.resource_stops,
        "child_errors": aggregate.child_errors,
        "invalid_relations": aggregate.invalid_relations,
        "duplicates": aggregate.duplicates,
        "verification_rejections": aggregate.verification_rejections,
        "peak_rss_kib": aggregate.max_peak_rss_kib,
        "actual_max_processed_degree": aggregate.max_processed_degree,
        "max_macaulay_rows": aggregate.max_rows,
        "max_macaulay_columns": aggregate.max_columns,
        "max_macaulay_nonzeros": aggregate.max_nonzeros,
    })
}

fn target_block_key(record: &RawRecord) -> String {
    format!("{}:{}", record.curve.b, record.target.index)
}

fn percentile(mut values: Vec<f64>, quantile: f64) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    values.sort_by(f64::total_cmp);
    let index = ((values.len() - 1) as f64 * quantile).ceil() as usize;
    values.get(index).copied()
}

fn bootstrap_upper(
    records: &[RawRecord],
    p: u64,
    candidate: &str,
    baseline: &str,
    repetitions: usize,
) -> Option<f64> {
    let mut blocks = BTreeMap::<String, BTreeMap<String, Vec<&RawRecord>>>::new();
    for record in records.iter().filter(|record| {
        record.curve.p == p && record.target.kind == "natural" && !record.attempt.aa_replica
    }) {
        blocks
            .entry(target_block_key(record))
            .or_default()
            .entry(record.attempt.scheduled_label.clone())
            .or_default()
            .push(record);
    }
    let blocks: Vec<_> = blocks.values().collect();
    if blocks.len() < 3 || repetitions == 0 {
        return None;
    }
    let mut state = derived_seed(0x4254_5354_5241_5031, "bootstrap", &[p]);
    let mut ratios = Vec::with_capacity(repetitions);
    for _ in 0..repetitions {
        let mut candidate_cost = 0u128;
        let mut candidate_rank = 0usize;
        let mut baseline_cost = 0u128;
        let mut baseline_rank = 0usize;
        for _ in 0..blocks.len() {
            let block = blocks[splitmix64(&mut state) as usize % blocks.len()];
            for (label, cost, rank) in [
                (candidate, &mut candidate_cost, &mut candidate_rank),
                (baseline, &mut baseline_cost, &mut baseline_rank),
            ] {
                if let Some(rows) = block.get(label) {
                    *cost += rows.iter().map(|row| charged_ns(row)).sum::<u128>();
                    *rank += rows
                        .iter()
                        .map(|row| row.adjudication.rank_delta)
                        .sum::<usize>();
                }
            }
        }
        if candidate_rank == 0 || baseline_rank == 0 || baseline_cost == 0 {
            continue;
        }
        ratios.push(
            (candidate_cost as f64 / candidate_rank as f64)
                / (baseline_cost as f64 / baseline_rank as f64),
        );
    }
    if ratios.len() * 20 < repetitions * 19 {
        return None;
    }
    // Six preregistered size-by-candidate tests.  The 1-alpha/6 bound is
    // conservative family-wise control and is valid without post-hoc ordering.
    percentile(ratios, 1.0 - 0.05 / 6.0)
}

fn is_lower_hex(value: &str, length: usize) -> bool {
    value.len() == length
        && value
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
}

fn is_image_digest(value: &str) -> bool {
    let Some((name, digest)) = value.split_once("@sha256:") else {
        return false;
    };
    !name.is_empty()
        && !name.bytes().any(|byte| byte.is_ascii_whitespace())
        && !digest.contains('@')
        && is_lower_hex(digest, 64)
}

fn is_uid(value: &str) -> bool {
    let components: Vec<_> = value.split('-').collect();
    components.len() == 5
        && components
            .iter()
            .zip([8usize, 4, 4, 4, 12])
            .all(|(component, length)| is_lower_hex(component, length))
}

fn validate_raw_records(
    records: &[RawRecord],
    frozen: &FrozenRunConfig,
) -> Result<RawReplayReceipt, String> {
    let first = records.first().ok_or("raw record is empty")?;
    if first.provenance.protocol_id != PROTOCOL_ID
        || first.provenance.protocol_sha256 != frozen.canonical_sha256
        || first.provenance.protocol_file_sha256 != frozen.file_sha256
        || first.provenance.source_commit != frozen.instrument_commit
        || first.provenance.git_dirty_at_start
        || !is_lower_hex(&first.provenance.binary_sha256, 64)
    {
        return Err("raw provenance does not match the frozen instrument".into());
    }
    let allocations = frozen
        .targets_per_kind
        .saturating_mul(2 * Arm::ALL.len() + 1)
        .max(1) as u64;
    let mut rank_rows = BTreeMap::<String, Vec<Vec<u64>>>::new();
    let mut relation_sets = BTreeMap::<String, BTreeSet<Vec<u64>>>::new();
    let mut cell_retries = BTreeMap::<String, Vec<(usize, bool)>>::new();
    let mut preprocessing_by_curve = BTreeMap::<(u64, u64), u64>::new();
    let mut targets = BTreeSet::<(u64, u64, String, usize)>::new();
    let mut previous_ordinal = None;
    let mut relations_replayed = 0usize;
    let mut accepted_independent_relations = 0usize;
    for (index, record) in records.iter().enumerate() {
        let fail = |message: &str| format!("raw row {}: {message}", index + 1);
        if record.schema != RAW_SCHEMA
            || record.provenance != first.provenance
            || record.provenance.git_dirty_at_start
            || record.provenance.solver != "crypto_lib::cryptanalysis::f4_fp::solve_visit"
            || record.provenance.term_order != "grevlex"
        {
            return Err(fail("inconsistent or untrusted provenance"));
        }
        let &(order, base_size) = frozen
            .curves
            .get(&(record.curve.p, record.curve.b))
            .ok_or_else(|| fail("curve is not in the frozen panel"))?;
        if record.curve.a != record.curve.p - 3
            || record.curve.subgroup_order != order
            || record.curve.factor_base.len() != base_size
        {
            return Err(fail("curve order, model, or factor-base size changed"));
        }
        let spec = CurveSpec {
            p: record.curve.p,
            b: record.curve.b,
            order,
            base_size,
        };
        let panel_index = PANEL
            .iter()
            .position(|candidate| candidate.p == spec.p && candidate.b == spec.b)
            .ok_or_else(|| fail("curve is not in the compiled panel"))?;
        let (curve, generator, base) = checked_curve(spec).map_err(|error| fail(&error))?;
        let expected_base: Vec<_> = base.iter().map(|point| [point.x, point.y]).collect();
        if record.curve.generator != [generator.x, generator.y]
            || record.curve.factor_base != expected_base
            || record.curve.factor_base_sha256 != factor_base_sha256(&curve, order, &base)
        {
            return Err(fail("generator or oriented factor base changed"));
        }
        if record.target.index >= frozen.targets_per_kind
            || !matches!(record.target.kind.as_str(), "natural" | "planted")
        {
            return Err(fail("target identity is outside the frozen stream"));
        }
        let kind_offset = usize::from(record.target.kind == "natural");
        let target_seed = derived_seed(
            frozen.master_seed,
            "target",
            &[
                record.curve.p,
                record.curve.b,
                kind_offset as u64,
                record.target.index as u64,
            ],
        );
        let expected_target = if record.target.kind == "planted" {
            planted_target(&curve, &base, target_seed)
        } else {
            natural_target(&curve, order, generator, target_seed)
        };
        if record.target.stream_seed != target_seed
            || record.target.point != [expected_target.x, expected_target.y]
            || record.target.column != kind_offset * frozen.targets_per_kind + record.target.index
            || record.target.coefficient != 1
        {
            return Err(fail("target point or target-column binding changed"));
        }
        targets.insert((
            record.curve.p,
            record.curve.b,
            record.target.kind.clone(),
            record.target.index,
        ));
        let schedule = shuffled_schedule(
            frozen.master_seed,
            spec,
            &record.target.kind,
            record.target.index,
        );
        let Some((label, arm, aa_replica)) = schedule.get(record.attempt.schedule_position) else {
            return Err(fail("schedule position is outside the frozen schedule"));
        };
        if record.attempt.scheduled_label != *label
            || record.attempt.arm != *arm
            || record.attempt.aa_replica != *aa_replica
        {
            return Err(fail("interleaved arm schedule changed"));
        }
        let retry_limit = if arm.slices() == 0 || *aa_replica {
            1
        } else {
            frozen.slice_retries
        };
        let slice_seed = derived_seed(
            frozen.master_seed,
            "slice",
            &[
                record.curve.p,
                record.curve.b,
                kind_offset as u64,
                record.target.index as u64,
                *arm as u64,
                u64::from(*aa_replica),
                record.attempt.retry_index as u64,
            ],
        );
        if record.attempt.retry_limit != retry_limit
            || record.attempt.retry_index >= retry_limit
            || record.attempt.slice_seed != slice_seed
            || record.attempt.timeout_ms != frozen.timeout_ms
            || record.attempt.max_degree != frozen.max_degree
            || record.attempt.limits != frozen.limits
        {
            return Err(fail("retry, seed, or resource budget changed"));
        }
        let expected_attempt_id = format!(
            "{}-p{}-b{}-{}-{:03}-{}-r{}",
            record.provenance.run_id,
            record.curve.p,
            record.curve.b,
            record.target.kind,
            record.target.index,
            record.attempt.scheduled_label,
            record.attempt.retry_index
        );
        if record.attempt.attempt_id != expected_attempt_id {
            return Err(fail("attempt id changed"));
        }
        let ordinal = (
            panel_index,
            kind_offset,
            record.target.index,
            record.attempt.schedule_position,
            record.attempt.retry_index,
        );
        if previous_ordinal.is_some_and(|previous| previous >= ordinal) {
            return Err(fail("raw rows are not in the frozen execution order"));
        }
        previous_ordinal = Some(ordinal);
        let cell_key = format!(
            "{}:{}:{}:{}:{}",
            record.curve.p,
            record.curve.b,
            record.target.kind,
            record.target.index,
            record.attempt.scheduled_label
        );
        cell_retries.entry(cell_key).or_default().push((
            record.attempt.retry_index,
            record.adjudication.accepted_independent_relation,
        ));
        match preprocessing_by_curve.entry((record.curve.p, record.curve.b)) {
            std::collections::btree_map::Entry::Vacant(entry) => {
                entry.insert(record.curve.preprocessing_total_ns);
            }
            std::collections::btree_map::Entry::Occupied(entry)
                if *entry.get() != record.curve.preprocessing_total_ns =>
            {
                return Err(fail("curve preprocessing total changed between rows"));
            }
            std::collections::btree_map::Entry::Occupied(_) => {}
        }
        let expected_preprocessing = if record.attempt.retry_index == 0 {
            record.curve.preprocessing_total_ns.div_ceil(allocations)
        } else {
            0
        };
        if record.curve.preprocessing_allocated_ns != expected_preprocessing {
            return Err(fail("preprocessing allocation is not matched across arms"));
        }
        if record.outcome.is_some() != record.adjudication.child_exit_success {
            return Err(fail("child exit status and parsed payload disagree"));
        }
        if let Some(outcome) = &record.outcome {
            if outcome.arm != record.attempt.arm {
                return Err(fail("child outcome arm differs from the scheduled arm"));
            }
            let system = build_system(
                &curve,
                &base,
                expected_target,
                record.attempt.arm,
                record.attempt.slice_seed,
            )
            .map_err(|error| fail(&format!("cannot rebuild child system: {error}")))?;
            if outcome.variables != system.names.len()
                || outcome.equations != system.equations.len()
                || outcome.equation_terms != system.equation_terms
                || outcome.max_input_degree != system.max_input_degree
                || outcome.minor_equations != system.minor_equations
                || outcome.pluecker_nonzero_equations != system.pluecker_nonzero_equations
            {
                return Err(fail(
                    "child system telemetry differs from the rebuilt ideal",
                ));
            }
        }
        let rank_key = format!(
            "{}:{}:{}",
            record.curve.p, record.curve.b, record.attempt.scheduled_label
        );
        let rows = rank_rows.entry(rank_key.clone()).or_default();
        let relations = relation_sets.entry(rank_key).or_default();
        let rank_before = rank_mod_prime(rows, order);
        let mut canonical = None;
        if let Some(relation) = record
            .outcome
            .as_ref()
            .and_then(|outcome| outcome.relation.as_ref())
        {
            relations_replayed += 1;
            if relation.len() != base_size + 1 || relation[base_size] != 1 {
                return Err(fail(
                    "child relation has the wrong length or target coefficient",
                ));
            }
            let mut replay_ops = GroupOps::default();
            let mut replay = PrimePoint::INFINITY;
            for (&coefficient, point) in relation[..base_size].iter().zip(&base) {
                let scalar = i128::from(coefficient).rem_euclid(i128::from(order)) as u64;
                let term = curve.mul(&mut replay_ops, *point, scalar);
                replay = curve.add(&mut replay_ops, replay, term);
            }
            let target_scalar =
                i128::from(relation[base_size]).rem_euclid(i128::from(order)) as u64;
            let target_term = curve.mul(&mut replay_ops, expected_target, target_scalar);
            replay = curve.add(&mut replay_ops, replay, target_term);
            if !replay.infinity {
                return Err(fail("signed relation fails independent curve replay"));
            }
            let mut expanded = vec![0i64; base_size + 2 * frozen.targets_per_kind];
            expanded[..base_size].copy_from_slice(&relation[..base_size]);
            expanded[base_size + record.target.column] = relation[base_size];
            canonical = canonical_relation(expanded, order);
            if canonical.is_none() {
                return Err(fail("child relation canonicalizes to zero"));
            }
        }
        let duplicate = canonical
            .as_ref()
            .is_some_and(|relation| relations.contains(relation));
        let tautology = canonical.as_ref().is_some_and(|relation| {
            relation[base_size..]
                .iter()
                .all(|coefficient| *coefficient == 0)
        });
        let mut rank_after = rank_before;
        let mut accepted = false;
        if let Some(relation) = canonical.as_ref().filter(|_| !duplicate && !tautology) {
            let mut prospective = rows.clone();
            prospective.push(relation.clone());
            rank_after = rank_mod_prime(&prospective, order);
            if rank_after > rank_before {
                rows.push(relation.clone());
                relations.insert(relation.clone());
                accepted = true;
            }
        }
        let canonical_sha = canonical.as_ref().map(sha256_serialized);
        if record.adjudication.rank_before != rank_before
            || record.adjudication.rank_after != rank_after
            || record.adjudication.rank_delta != rank_after - rank_before
            || record.adjudication.duplicate != duplicate
            || record.adjudication.tautology != tautology
            || record.adjudication.accepted_independent_relation != accepted
            || record.adjudication.canonical_relation != canonical
            || record.adjudication.canonical_relation_sha256 != canonical_sha
            || record.adjudication.invalid_relation.is_some()
        {
            return Err(fail("relation adjudication or rank does not replay"));
        }
        accepted_independent_relations += usize::from(accepted);
    }
    let compiled_panel: BTreeMap<_, _> = PANEL
        .iter()
        .map(|spec| ((spec.p, spec.b), (spec.order, spec.base_size)))
        .collect();
    if compiled_panel != frozen.curves {
        return Err("compiled curve panel differs from the frozen protocol".into());
    }
    let mut expected_cells = 0usize;
    for spec in PANEL {
        for kind in ["planted", "natural"] {
            for target_index in 0..frozen.targets_per_kind {
                for (label, arm, aa_replica) in
                    shuffled_schedule(frozen.master_seed, spec, kind, target_index)
                {
                    expected_cells += 1;
                    let key = format!("{}:{}:{}:{}:{}", spec.p, spec.b, kind, target_index, label);
                    let retries = cell_retries
                        .get(&key)
                        .ok_or_else(|| format!("frozen target-arm cell is missing: {key}"))?;
                    let retry_limit = if arm.slices() == 0 || aa_replica {
                        1
                    } else {
                        frozen.slice_retries
                    };
                    if retries.is_empty()
                        || retries.len() > retry_limit
                        || retries
                            .iter()
                            .enumerate()
                            .any(|(expected, (actual, _))| expected != *actual)
                        || retries[..retries.len() - 1]
                            .iter()
                            .any(|(_, accepted)| *accepted)
                        || (!retries.last().is_some_and(|(_, accepted)| *accepted)
                            && retries.len() != retry_limit)
                    {
                        return Err(format!(
                            "frozen retry/early-stop sequence is incomplete for {key}"
                        ));
                    }
                }
            }
            let expected_targets = frozen.targets_per_kind;
            let observed_targets = targets
                .iter()
                .filter(|(p, b, observed_kind, _)| {
                    *p == spec.p && *b == spec.b && observed_kind == kind
                })
                .count();
            if observed_targets != expected_targets {
                return Err(format!(
                    "target stream p={} b={} kind={} has {} rows, expected {}",
                    spec.p, spec.b, kind, observed_targets, expected_targets
                ));
            }
        }
    }
    if cell_retries.len() != expected_cells {
        return Err("raw file contains an unexpected target-arm cell".into());
    }
    Ok(RawReplayReceipt {
        records: records.len(),
        expected_target_arm_cells: expected_cells,
        curves: frozen.curves.len(),
        targets: targets.len(),
        relations_replayed,
        accepted_independent_relations,
        rank_decisions_recomputed: records.len(),
        deterministic_stream_complete: true,
    })
}

fn validate_l2_admission(
    path: &Path,
    first: &RawRecord,
    raw_sha256: &str,
) -> Result<String, Box<dyn std::error::Error>> {
    let receipt: L2AdmissionReceipt = serde_json::from_reader(File::open(path)?)?;
    if receipt.schema != "lfd-pf-coupled-l2-admission/v1"
        || !receipt.admitted
        || receipt.isolation_profile != "l2"
        || receipt.node_pool != "cpu-l2-spot"
        || receipt.cpu_isolation != "v6"
        || receipt.measurement_toleration != "l2"
        || !receipt.resource_requests_equal_limits
        || receipt.cpu != 4
        || receipt.memory != "16Gi"
        || receipt.instance_type != "m8a.2xlarge"
        || receipt.retries != 0
        || receipt.pod_exit_code != 0
        || receipt.source_commit != first.provenance.source_commit
        || receipt.protocol_sha256 != first.provenance.protocol_sha256
        || receipt.binary_sha256 != first.provenance.binary_sha256
        || receipt.raw_sha256 != raw_sha256
        || !is_image_digest(&receipt.image_digest)
        || !is_lower_hex(&receipt.request_sha256, 64)
        || !is_lower_hex(&receipt.manifest_sha256, 64)
        || !is_uid(&receipt.job_uid)
        || !is_uid(&receipt.pod_uid)
    {
        return Err("L2 admission receipt is missing identity or isolation evidence".into());
    }
    sha256_file(path)
}

fn validate_external_control(
    path: &Path,
    first: &RawRecord,
    raw_sha256: &str,
) -> Result<String, Box<dyn std::error::Error>> {
    let receipt: ExternalControlReceipt = serde_json::from_reader(File::open(path)?)?;
    if receipt.schema != "lfd-pf-coupled-external-control/v1"
        || !receipt.verified
        || receipt.solver != "msolve"
        || receipt.source_commit != first.provenance.source_commit
        || receipt.protocol_sha256 != first.provenance.protocol_sha256
        || receipt.binary_sha256 != first.provenance.binary_sha256
        || receipt.raw_sha256 != raw_sha256
        || receipt.systems_checked == 0
        || !receipt.same_input_hashes_verified
        || receipt.failures != 0
        || !is_lower_hex(&receipt.transcript_sha256, 64)
    {
        return Err("external control receipt is not a verified same-input msolve run".into());
    }
    sha256_file(path)
}

fn read_raw_records(path: &Path) -> Result<Vec<RawRecord>, Box<dyn std::error::Error>> {
    let mut records = Vec::new();
    for (line_number, line) in BufReader::new(File::open(path)?).lines().enumerate() {
        let line = line?;
        let record: RawRecord = serde_json::from_str(&line)
            .map_err(|error| format!("{}:{}: {error}", path.display(), line_number + 1))?;
        if record.schema != RAW_SCHEMA {
            return Err(format!("unexpected schema on line {}", line_number + 1).into());
        }
        records.push(record);
    }
    if records.is_empty() {
        return Err("raw record is empty".into());
    }
    Ok(records)
}

fn verify_raw(args: VerifyRawArgs) -> Result<(), Box<dyn std::error::Error>> {
    let frozen = frozen_run_config(&args.protocol)?;
    let raw_sha256 = sha256_file(&args.input)?;
    let records = read_raw_records(&args.input)?;
    let replay = validate_raw_records(&records, &frozen)?;
    let l2_admission_sha256 = args
        .l2_admission
        .as_deref()
        .map(|path| validate_l2_admission(path, &records[0], &raw_sha256))
        .transpose()?;
    let receipt = json!({
        "schema": "lfd-pf-coupled-raw-verification/v1",
        "protocol_id": PROTOCOL_ID,
        "protocol_sha256": frozen.canonical_sha256,
        "protocol_file_sha256": frozen.file_sha256,
        "source_commit": records[0].provenance.source_commit,
        "binary_sha256": records[0].provenance.binary_sha256,
        "run_id": records[0].provenance.run_id,
        "raw_path": args.input,
        "raw_sha256": raw_sha256,
        "l2_admission_receipt_sha256": l2_admission_sha256,
        "l2_admitted": l2_admission_sha256.is_some(),
        "replay": replay,
        "verified": true,
    });
    let mut writer = BufWriter::new(File::create(&args.out)?);
    serde_json::to_writer_pretty(&mut writer, &receipt)?;
    writer.write_all(b"\n")?;
    Ok(())
}

fn analyse(args: AnalyseArgs) -> Result<(), Box<dyn std::error::Error>> {
    let frozen = frozen_run_config(&args.protocol)?;
    let raw_sha256 = sha256_file(&args.input)?;
    let records = read_raw_records(&args.input)?;
    let raw_replay = validate_raw_records(&records, &frozen)?;
    let mut per_size = BTreeMap::<String, serde_json::Value>::new();
    let mut candidate_all_sizes =
        BTreeMap::from([("degree-two", true), ("degree-two-minors", true)]);
    for p in [127u64, 769, 12_289] {
        let mut arms = serde_json::Map::new();
        let mut aggregate_by_label = BTreeMap::<String, Aggregate>::new();
        for label in Arm::ALL.into_iter().map(Arm::id) {
            let selected: Vec<_> = records
                .iter()
                .filter(|record| {
                    record.curve.p == p
                        && record.target.kind == "natural"
                        && !record.attempt.aa_replica
                        && record.attempt.scheduled_label == label
                })
                .collect();
            let value = aggregate(&selected);
            arms.insert(label.into(), aggregate_json(&value));
            aggregate_by_label.insert(label.into(), value);
        }
        let baseline_labels = ["s3-chain", "s3-balanced", "direct-function", "degree-one"];
        let fastest_baseline = baseline_labels
            .iter()
            .filter_map(|label| {
                let value = aggregate_by_label.get(*label)?;
                (value.rank != 0
                    && value.timeouts == 0
                    && value.resource_stops == 0
                    && value.child_errors == 0)
                    .then_some((*label, value.charged_ns as f64 / value.rank as f64))
            })
            .min_by(|left, right| left.1.total_cmp(&right.1));
        let mut comparisons = serde_json::Map::new();
        for candidate_label in ["degree-two", "degree-two-minors"] {
            let candidate = &aggregate_by_label[candidate_label];
            let baseline_aggregate = fastest_baseline.map(|(label, _)| &aggregate_by_label[label]);
            let observed = fastest_baseline.and_then(|(_, baseline_cost)| {
                (candidate.rank != 0).then_some(
                    (candidate.charged_ns as f64 / candidate.rank as f64) / baseline_cost,
                )
            });
            let counted_ratio = baseline_aggregate.and_then(|baseline| {
                (candidate.rank != 0 && baseline.rank != 0 && baseline.counted_work() != 0)
                    .then_some(
                        (candidate.counted_work() as f64 / candidate.rank as f64)
                            / (baseline.counted_work() as f64 / baseline.rank as f64),
                    )
            });
            let upper = fastest_baseline.and_then(|(baseline, _)| {
                bootstrap_upper(
                    &records,
                    p,
                    candidate_label,
                    baseline,
                    args.bootstrap_repetitions,
                )
            });
            let pass = observed.is_some_and(|ratio| ratio <= 0.80)
                && upper.is_some_and(|ratio| ratio < 0.80)
                && counted_ratio.is_some_and(|ratio| ratio < 1.0)
                && candidate.invalid_relations == 0
                && candidate.timeouts == 0
                && candidate.resource_stops == 0
                && candidate.child_errors == 0
                && baseline_aggregate.is_some_and(|baseline| {
                    candidate.max_peak_rss_kib <= baseline.max_peak_rss_kib
                });
            *candidate_all_sizes.get_mut(candidate_label).unwrap() &= pass;
            comparisons.insert(
                candidate_label.into(),
                json!({
                    "fastest_baseline": fastest_baseline.map(|(label, _)| label),
                    "observed_cost_ratio": observed,
                    "counted_work_ratio": counted_ratio,
                    "paired_bootstrap_bonferroni_familywise_95_upper": upper,
                    "passes_20_percent_gate": pass,
                }),
            );
        }
        per_size.insert(
            p.to_string(),
            json!({
                "arms": arms,
                "comparisons": comparisons,
            }),
        );
    }
    let mut aa_ratios = Vec::new();
    let mut aa_blocks = BTreeMap::<String, BTreeMap<String, Vec<&RawRecord>>>::new();
    for record in records
        .iter()
        .filter(|record| record.target.kind == "natural")
    {
        let key = format!(
            "{}:{}:{}",
            record.curve.p, record.curve.b, record.target.index
        );
        aa_blocks
            .entry(key)
            .or_default()
            .entry(record.attempt.scheduled_label.clone())
            .or_default()
            .push(record);
    }
    for block in aa_blocks.values() {
        if let (Some(a), Some(b)) = (block.get("s3-chain"), block.get("s3-chain-aa")) {
            let a_cost: u128 = a.iter().map(|row| charged_ns(row)).sum();
            let b_cost: u128 = b.iter().map(|row| charged_ns(row)).sum();
            if a_cost != 0 {
                aa_ratios.push(b_cost as f64 / a_cost as f64);
            }
        }
    }
    let aa_median = percentile(aa_ratios.clone(), 0.5);
    let aa_p95 = percentile(aa_ratios, 0.95);
    let measurement_classes: BTreeSet<_> = records
        .iter()
        .map(|record| record.provenance.measurement_class.as_str())
        .collect();
    let l2_admission_sha256 = args
        .l2_admission
        .as_deref()
        .map(|path| validate_l2_admission(path, &records[0], &raw_sha256))
        .transpose()?;
    // A free-form row label is descriptive only.  Scientific L2 admission
    // comes exclusively from the independent Job/Pod-bound receipt above.
    let native_l2 = l2_admission_sha256.is_some();
    let invalid_total: usize = records
        .iter()
        .filter(|record| record.adjudication.invalid_relation.is_some())
        .count();
    let algorithmic_pass = candidate_all_sizes.values().any(|pass| *pass) && invalid_total == 0;
    let external_control_sha256 = args
        .external_control
        .as_deref()
        .map(|path| validate_external_control(path, &records[0], &raw_sha256))
        .transpose()?;
    let external_verified = external_control_sha256.is_some();
    let admitted = native_l2 && algorithmic_pass && external_verified;
    let engineering_gate = if !algorithmic_pass {
        "fail"
    } else if !native_l2 {
        "not-admissible-without-native-l2"
    } else if !external_verified {
        "inconclusive-external-control-missing"
    } else {
        "pass"
    };
    let summary = json!({
        "schema": "lfd-pf-coupled-summary/v1",
        "protocol_id": PROTOCOL_ID,
        "protocol_sha256": frozen.canonical_sha256,
        "protocol_file_sha256": frozen.file_sha256,
        "raw_path": args.input,
        "raw_sha256": raw_sha256,
        "records": records.len(),
        "raw_replay": raw_replay,
        "measurement_classes": measurement_classes,
        "primary_population": "natural targets only; planted targets are positive controls",
        "cost_definition": "preprocessing allocation + max(full child-process wall, construction + solver + verification with timeout solver raised to the full cap); every retry, startup, failure, and glue cost is charged once",
        "rank_field": "prime subgroup order N (never p)",
        "per_size": per_size,
        "aa": {
            "pairs": aa_blocks.len(),
            "median_replica_over_original_cost": aa_median,
            "p95_replica_over_original_cost": aa_p95,
        },
        "invalid_relation_rows": invalid_total,
        "candidate_all_three_size_gates": candidate_all_sizes,
        "algorithmic_20_percent_gate": algorithmic_pass,
        "native_l2_admission": native_l2,
        "l2_admission_receipt_sha256": l2_admission_sha256,
        "engineering_gate": engineering_gate,
        "s59": if admitted { "eligible-but-not-run" } else { "not-eligible" },
        "external_solver": {
            "verified_same_input_control": external_verified,
            "control_receipt_sha256": external_control_sha256,
            "qualification": "presence is never sufficient; a source/protocol-bound same-input msolve transcript must verify",
        },
    });
    let mut writer = BufWriter::new(File::create(&args.out)?);
    serde_json::to_writer_pretty(&mut writer, &summary)?;
    writer.write_all(b"\n")?;
    Ok(())
}

fn inventory() -> Result<(), Box<dyn std::error::Error>> {
    let mut curves = Vec::new();
    for spec in PANEL {
        let (curve, g, base) = checked_curve(spec)?;
        let smoke_target = planted_target(&curve, &base, 19);
        curves.push(json!({
            "p": spec.p,
            "b": spec.b,
            "order": spec.order,
            "generator": [g.x, g.y],
            "base_size": spec.base_size,
            "factor_base": base.iter().map(|point| [point.x, point.y]).collect::<Vec<_>>(),
            "factor_base_sha256": factor_base_sha256(&curve, spec.order, &base),
            "development_smoke_target_seed_19": [smoke_target.x, smoke_target.y],
        }));
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "schema": "lfd-pf-coupled-inventory/v1",
            "protocol_id": PROTOCOL_ID,
            "curves": curves,
            "external_tools": {
                "msolve": command_output("sh", &["-c", "command -v msolve"]),
                "magma": command_output("sh", &["-c", "command -v magma"]),
                "singular": command_output("sh", &["-c", "command -v Singular"]),
            }
        }))?
    );
    Ok(())
}

fn small_prime(value: u64) -> bool {
    value >= 2
        && (2..)
            .take_while(|d| d * d <= value)
            .all(|d| !value.is_multiple_of(d))
}

fn discover(max_p: u64) -> Result<(), Box<dyn std::error::Error>> {
    let mut rows = Vec::new();
    for p in (5..=max_p).filter(|p| small_prime(*p)) {
        for b in 0..p {
            let Ok((curve, order)) = verified_prime_order_curve(p, b) else {
                continue;
            };
            let Ok(base) = factor_base(&curve, 2) else {
                continue;
            };
            rows.push(json!({
                "p": p,
                "b": b,
                "order": order,
                "base": base.iter().map(|point| [point.x, point.y]).collect::<Vec<_>>(),
            }));
        }
    }
    println!("{}", serde_json::to_string_pretty(&rows)?);
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    match Cli::parse().command {
        Command::Inventory => inventory(),
        Command::Discover { max_p } => discover(max_p),
        Command::Attempt(args) => run_attempt(args),
        Command::Run(args) => run_panel(args),
        Command::Analyse(args) => analyse(args),
        Command::VerifyRaw(args) => verify_raw(args),
        Command::ExportMsolve(args) => export_msolve(args),
    }
}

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
use crypto_lib::cryptanalysis::ic_boundary::{PrimeCurve, PrimePoint};
use serde::{Deserialize, Serialize};
use serde_json::json;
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
    #[arg(long, default_value_t = 2_000)]
    bootstrap_repetitions: usize,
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
        base_size: 3,
    },
    CurveSpec {
        p: 127,
        b: 23,
        order: 127,
        base_size: 3,
    },
    CurveSpec {
        p: 127,
        b: 57,
        order: 109,
        base_size: 3,
    },
    CurveSpec {
        p: 769,
        b: 4,
        order: 739,
        base_size: 4,
    },
    CurveSpec {
        p: 769,
        b: 9,
        order: 719,
        base_size: 4,
    },
    CurveSpec {
        p: 769,
        b: 45,
        order: 809,
        base_size: 4,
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

#[derive(Clone, Debug, Deserialize, Serialize)]
struct Provenance {
    protocol_id: String,
    protocol_sha256: String,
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

fn command_output(program: &str, args: &[&str]) -> String {
    ProcessCommand::new(program)
        .args(args)
        .output()
        .ok()
        .filter(|output| output.status.success())
        .map(|output| String::from_utf8_lossy(&output.stdout).trim().to_owned())
        .unwrap_or_else(|| "unavailable".into())
}

fn git_dirty() -> bool {
    ProcessCommand::new("git")
        .args(["status", "--porcelain"])
        .output()
        .map(|output| !output.stdout.is_empty())
        .unwrap_or(true)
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
    let (curve, _) = verified_prime_order_curve(args.p, args.b)?;
    let base = factor_base(&curve, args.base_size)?;
    let target = PrimePoint::affine(args.target_x, args.target_y);
    let outcome = solve_attempt(
        &curve,
        &base,
        target,
        arm,
        args.slice_seed,
        Duration::from_millis(args.budget.timeout_ms),
        args.budget.max_degree,
        args.budget.limits(),
    );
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
    if !args.protocol.is_file() {
        return Err(format!("protocol does not exist: {}", args.protocol.display()).into());
    }
    let dirty = git_dirty();
    if dirty && !args.allow_dirty {
        return Err(
            "refusing a measured run from a dirty worktree; use --allow-dirty only for development"
                .into(),
        );
    }
    let executable = std::env::current_exe()?;
    let provenance = Provenance {
        protocol_id: PROTOCOL_ID.into(),
        protocol_sha256: sha256_file(&args.protocol)?,
        run_id: args.run_id.clone(),
        source_commit: command_output("git", &["rev-parse", "HEAD"]),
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
        field_constraints: "five oriented factor-base selectors, each with an explicit finite domain and vanishing membership polynomial".into(),
    };
    let specs = panel(&args.panel)?;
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
        let allocations = (2 * args.targets_per_kind * Arm::ALL.len()).max(1) as u64;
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
                                preprocessing_allocated_ns: if retry_index == 0 && !aa_replica {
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
    child_wall_ns: u128,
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
            preprocessing
                + u128::from(outcome.construction_ns)
                + solver
                + u128::from(outcome.verification_ns)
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
        out.child_wall_ns += u128::from(record.adjudication.child_wall_ns);
        out.invalid_relations += usize::from(record.adjudication.invalid_relation.is_some());
        out.duplicates += usize::from(record.adjudication.duplicate);
        out.child_errors += usize::from(record.outcome.is_none());
        out.max_peak_rss_kib = out
            .max_peak_rss_kib
            .max(record.child_peak_rss_kib.unwrap_or(0));
        if let Some(outcome) = &record.outcome {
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
        "child_wall_total_ns": aggregate.child_wall_ns.to_string(),
        "child_wall_ns_per_independent_relation": (aggregate.rank != 0).then_some(aggregate.child_wall_ns as f64 / rank),
        "solver_field_operations": aggregate.field_ops.to_string(),
        "solver_field_operations_per_relation": (aggregate.rank != 0).then_some(aggregate.field_ops as f64 / rank),
        "root_field_multiplications": aggregate.root_muls.to_string(),
        "domain_field_multiplications": aggregate.domain_muls.to_string(),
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

fn analyse(args: AnalyseArgs) -> Result<(), Box<dyn std::error::Error>> {
    let mut records = Vec::<RawRecord>::new();
    for (line_number, line) in BufReader::new(File::open(&args.input)?).lines().enumerate() {
        let line = line?;
        let record: RawRecord = serde_json::from_str(&line)
            .map_err(|error| format!("{}:{}: {error}", args.input.display(), line_number + 1))?;
        if record.schema != RAW_SCHEMA {
            return Err(format!("unexpected schema on line {}", line_number + 1).into());
        }
        records.push(record);
    }
    if records.is_empty() {
        return Err("raw record is empty".into());
    }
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
                (candidate.rank != 0 && baseline.rank != 0 && baseline.field_ops != 0).then_some(
                    (candidate.field_ops as f64 / candidate.rank as f64)
                        / (baseline.field_ops as f64 / baseline.rank as f64),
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
    let native_l2 = measurement_classes.len() == 1
        && measurement_classes
            .first()
            .is_some_and(|class| class.contains("native-l2"));
    let invalid_total: usize = records
        .iter()
        .filter(|record| record.adjudication.invalid_relation.is_some())
        .count();
    let algorithmic_pass = candidate_all_sizes.values().any(|pass| *pass) && invalid_total == 0;
    let msolve = command_output("sh", &["-c", "command -v msolve"]);
    let magma = command_output("sh", &["-c", "command -v magma"]);
    let external_available = msolve != "unavailable";
    let admitted = native_l2 && algorithmic_pass && external_available;
    let engineering_gate = if !algorithmic_pass {
        "fail"
    } else if !native_l2 {
        "not-admissible-without-native-l2"
    } else if !external_available {
        "inconclusive-external-control-missing"
    } else {
        "pass"
    };
    let summary = json!({
        "schema": "lfd-pf-coupled-summary/v1",
        "protocol_id": PROTOCOL_ID,
        "raw_path": args.input,
        "raw_sha256": sha256_file(&args.input)?,
        "records": records.len(),
        "measurement_classes": measurement_classes,
        "primary_population": "natural targets only; planted targets are positive controls",
        "cost_definition": "preprocessing allocation + construction + solver + verification; timeout solver cost is raised to the full timeout cap; every retry and failure is charged",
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
        "engineering_gate": engineering_gate,
        "s59": if admitted { "eligible-but-not-run" } else { "not-eligible" },
        "external_solver": {
            "msolve_available_during_analysis": msolve,
            "magma_available_during_analysis": magma,
            "qualification": "not reproduced unless a same-input external transcript is attached",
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
    value >= 2 && (2..).take_while(|d| d * d <= value).all(|d| value % d != 0)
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
        Command::ExportMsolve(args) => export_msolve(args),
    }
}

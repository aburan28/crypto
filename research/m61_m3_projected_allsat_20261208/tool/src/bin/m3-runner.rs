use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeSet, HashMap};
use std::env;
use std::fs::{self, OpenOptions};
use std::io::Write;
use std::os::unix::process::{CommandExt, ExitStatusExt};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::thread;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

const LIMIT_BYTES: u64 = 2_147_483_648;
const CONTROL_SECONDS: u64 = 120;
const RANK_SECONDS: u64 = 30;
const R: u64 = 3_541;
const RECEIPT_SCHEMA: &str = "e40.m3-projected-executable-receipt/v1";
const PROTOCOL_COMMIT: &str = "83dbf948454064b7e5a087706a07f8f6dc5ffc48";

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
struct FileIdentity {
    path: String,
    bytes: u64,
    sha256: String,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct ToolIdentity {
    path: String,
    bytes: u64,
    sha256: String,
}

#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Builds {
    candidate: ToolIdentity,
    grader: ToolIdentity,
    runner: ToolIdentity,
}

#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Receipt {
    schema: String,
    source_commit: String,
    protocol_commit: String,
    cargo_lock_sha256: String,
    builds: Builds,
    build_environment: Value,
    pcc: String,
}

#[derive(Clone, Debug)]
struct Tools {
    candidate: PathBuf,
    grader: PathBuf,
}

#[derive(Clone, Debug, Serialize)]
struct CommandRecord {
    schema: &'static str,
    name: String,
    program: String,
    arguments: Vec<String>,
    started_unix_ms: u128,
    wall_ns: u128,
    protocol_wall_limit_seconds: u64,
    address_space_limit_bytes: u64,
    file_size_limit_bytes: u64,
    timed_out: bool,
    exit_code: Option<i32>,
    signal: Option<i32>,
    sampled_peak_rss_bytes: Option<u64>,
    stdout: FileIdentity,
    stderr: FileIdentity,
    pcc: &'static str,
}

#[derive(Clone, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(deny_unknown_fields)]
struct Witness {
    indices: [usize; 3],
    signs: [bool; 3],
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct PreCallManifest {
    schema: String,
    phase: String,
    base_size: usize,
    artifacts: Vec<FileIdentity>,
    candidate_visible_cases: Vec<String>,
    solver_calls_before_manifest: u64,
    candidate_received_expected_labels: bool,
    candidate_received_target_scalars: bool,
    candidate_received_witnesses: bool,
    candidate_received_factor_base_logs: bool,
    candidate_received_pair_or_half_tables: bool,
    candidate_received_truth_or_rank_state: bool,
    limits: Value,
    receipt: FileIdentity,
    executables: Value,
    checkpoint_s3_admitted: bool,
    checkpoint_s3_skip_reason: String,
    pcc: String,
}

fn digest(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

fn read_bytes(path: &Path) -> Result<Vec<u8>, String> {
    fs::read(path).map_err(|error| format!("read {}: {error}", path.display()))
}

fn read_json(path: &Path) -> Result<Value, String> {
    serde_json::from_slice(&read_bytes(path)?)
        .map_err(|error| format!("parse {}: {error}", path.display()))
}

fn read_typed<T: for<'de> Deserialize<'de>>(path: &Path) -> Result<T, String> {
    serde_json::from_slice(&read_bytes(path)?)
        .map_err(|error| format!("parse {}: {error}", path.display()))
}

fn write_json_new(path: &Path, value: &impl Serialize) -> Result<(), String> {
    let mut bytes = serde_json::to_vec_pretty(value).map_err(|error| error.to_string())?;
    bytes.push(b'\n');
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|error| format!("create {}: {error}", path.display()))?;
    file.write_all(&bytes)
        .map_err(|error| format!("write {}: {error}", path.display()))
}

fn file_identity(path: &Path, base: &Path) -> Result<FileIdentity, String> {
    let bytes = read_bytes(path)?;
    Ok(FileIdentity {
        path: path
            .strip_prefix(base)
            .unwrap_or(path)
            .display()
            .to_string(),
        bytes: bytes.len() as u64,
        sha256: digest(&bytes),
    })
}

fn verify_identity(identity: &FileIdentity, base: &Path) -> Result<(), String> {
    let path = base.join(&identity.path);
    let bytes = read_bytes(&path)?;
    if bytes.len() as u64 != identity.bytes || digest(&bytes) != identity.sha256 {
        return Err(format!("custody identity mismatch for {}", path.display()));
    }
    Ok(())
}

fn tool_path(repository: &Path, identity: &ToolIdentity) -> PathBuf {
    let path = PathBuf::from(&identity.path);
    if path.is_absolute() {
        path
    } else {
        repository.join(path)
    }
}

fn verify_tool(name: &str, path: &Path, identity: &ToolIdentity) -> Result<(), String> {
    let bytes = read_bytes(path)?;
    if bytes.len() as u64 != identity.bytes || digest(&bytes) != identity.sha256 {
        return Err(format!("{name} differs from executable receipt"));
    }
    Ok(())
}

fn git_output(repository: &Path, arguments: &[&str]) -> Result<String, String> {
    let output = Command::new("git")
        .arg("-C")
        .arg(repository)
        .args(arguments)
        .stdin(Stdio::null())
        .output()
        .map_err(|error| format!("run git: {error}"))?;
    if !output.status.success() {
        return Err(format!(
            "git {:?} failed: {}",
            arguments,
            String::from_utf8_lossy(&output.stderr).trim()
        ));
    }
    String::from_utf8(output.stdout)
        .map(|value| value.trim().to_owned())
        .map_err(|error| error.to_string())
}

fn load_tools(repository: &Path, receipt_path: &Path) -> Result<(Receipt, Tools), String> {
    let receipt: Receipt = read_typed(receipt_path)?;
    if receipt.schema != RECEIPT_SCHEMA
        || receipt.pcc != "unverified"
        || receipt.protocol_commit != PROTOCOL_COMMIT
        || !receipt.build_environment.is_object()
    {
        return Err("unexpected executable receipt schema or PCC status".into());
    }
    let candidate = tool_path(repository, &receipt.builds.candidate);
    let grader = tool_path(repository, &receipt.builds.grader);
    let runner = tool_path(repository, &receipt.builds.runner);
    verify_tool("candidate", &candidate, &receipt.builds.candidate)?;
    verify_tool("grader", &grader, &receipt.builds.grader)?;
    verify_tool("runner", &runner, &receipt.builds.runner)?;
    let current = fs::canonicalize(
        env::current_exe().map_err(|error| format!("resolve current executable: {error}"))?,
    )
    .map_err(|error| error.to_string())?;
    if current != fs::canonicalize(runner).map_err(|error| error.to_string())? {
        return Err("the running binary is not the receipted runner".into());
    }
    let lock = repository.join("research/m61_m3_projected_allsat_20261208/tool/Cargo.lock");
    if digest(&read_bytes(&lock)?) != receipt.cargo_lock_sha256 {
        return Err("Cargo.lock differs from executable receipt".into());
    }
    let ancestor = Command::new("git")
        .arg("-C")
        .arg(repository)
        .args([
            "merge-base",
            "--is-ancestor",
            &receipt.source_commit,
            "HEAD",
        ])
        .stdin(Stdio::null())
        .status()
        .map_err(|error| format!("run git merge-base: {error}"))?;
    if !ancestor.success() {
        return Err("receipt source commit is not an ancestor of HEAD".into());
    }
    Ok((receipt, Tools { candidate, grader }))
}

fn unix_ms() -> Result<u128, String> {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|duration| duration.as_millis())
        .map_err(|error| error.to_string())
}

fn process_rss_bytes(pid: u32) -> Option<u64> {
    let status = fs::read_to_string(format!("/proc/{pid}/status")).ok()?;
    let line = status.lines().find(|line| line.starts_with("VmRSS:"))?;
    line.split_whitespace()
        .nth(1)?
        .parse::<u64>()
        .ok()?
        .checked_mul(1024)
}

fn run_recorded(
    output: &Path,
    name: &str,
    program: &Path,
    arguments: &[String],
    timeout_seconds: u64,
) -> Result<CommandRecord, String> {
    let commands = output.join("commands");
    fs::create_dir_all(&commands).map_err(|error| error.to_string())?;
    let stdout_path = commands.join(format!("{name}.stdout"));
    let stderr_path = commands.join(format!("{name}.stderr"));
    let stdout = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&stdout_path)
        .map_err(|error| format!("create {}: {error}", stdout_path.display()))?;
    let stderr = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&stderr_path)
        .map_err(|error| format!("create {}: {error}", stderr_path.display()))?;
    let mut command = Command::new(program);
    command
        .args(arguments)
        .stdin(Stdio::null())
        .stdout(Stdio::from(stdout))
        .stderr(Stdio::from(stderr))
        .env("LC_ALL", "C")
        .env("OMP_NUM_THREADS", "1")
        .env("OPENBLAS_NUM_THREADS", "1")
        .env("MKL_NUM_THREADS", "1")
        .env("RAYON_NUM_THREADS", "1");
    // SAFETY: only async-signal-safe setrlimit calls run between fork/exec.
    unsafe {
        command.pre_exec(|| {
            let limit = libc::rlimit {
                rlim_cur: LIMIT_BYTES,
                rlim_max: LIMIT_BYTES,
            };
            let core = libc::rlimit {
                rlim_cur: 0,
                rlim_max: 0,
            };
            if libc::setrlimit(libc::RLIMIT_AS, &limit) != 0
                || libc::setrlimit(libc::RLIMIT_FSIZE, &limit) != 0
                || libc::setrlimit(libc::RLIMIT_CORE, &core) != 0
            {
                return Err(std::io::Error::last_os_error());
            }
            Ok(())
        });
    }
    let started_unix_ms = unix_ms()?;
    let started = Instant::now();
    let mut child = command
        .spawn()
        .map_err(|error| format!("spawn {}: {error}", program.display()))?;
    let mut peak = None::<u64>;
    let mut timed_out = false;
    let status = loop {
        if let Some(rss) = process_rss_bytes(child.id()) {
            peak = Some(peak.unwrap_or(0).max(rss));
        }
        if let Some(status) = child.try_wait().map_err(|error| error.to_string())? {
            break status;
        }
        if started.elapsed() >= Duration::from_secs(timeout_seconds) {
            timed_out = true;
            child
                .kill()
                .map_err(|error| format!("kill timed-out {name}: {error}"))?;
            break child.wait().map_err(|error| error.to_string())?;
        }
        thread::sleep(Duration::from_millis(10));
    };
    let record = CommandRecord {
        schema: "e40.m3-projected-command/v1",
        name: name.into(),
        program: program.display().to_string(),
        arguments: arguments.to_vec(),
        started_unix_ms,
        wall_ns: started.elapsed().as_nanos(),
        protocol_wall_limit_seconds: timeout_seconds,
        address_space_limit_bytes: LIMIT_BYTES,
        file_size_limit_bytes: LIMIT_BYTES,
        timed_out,
        exit_code: status.code(),
        signal: status.signal(),
        sampled_peak_rss_bytes: peak,
        stdout: file_identity(&stdout_path, output)?,
        stderr: file_identity(&stderr_path, output)?,
        pcc: "unverified",
    };
    write_json_new(&commands.join(format!("{name}.record.json")), &record)?;
    Ok(record)
}

fn require_success(record: &CommandRecord) -> Result<(), String> {
    if record.timed_out || record.exit_code != Some(0) {
        return Err(format!(
            "{} failed: timeout={}, exit={:?}, signal={:?}",
            record.name, record.timed_out, record.exit_code, record.signal
        ));
    }
    Ok(())
}

fn case_name(ordinal: usize) -> String {
    format!("case-{ordinal:02}")
}

fn relation_path(output: &Path, case: &str) -> PathBuf {
    output
        .join("fixtures")
        .join(format!("{case}.relation.json"))
}

fn case_directory(output: &Path, phase: &str, case: &str) -> PathBuf {
    output.join(phase).join(case)
}

fn formula_path(output: &Path, phase: &str, case: &str) -> PathBuf {
    case_directory(output, phase, case).join("formula.cnf")
}

fn formula_manifest_path(output: &Path, phase: &str, case: &str) -> PathBuf {
    case_directory(output, phase, case).join("formula.manifest.json")
}

fn all_numeric_leaves_zero(value: &Value) -> bool {
    match value {
        Value::Number(number) => number.as_u64() == Some(0),
        Value::Object(map) => map.values().all(all_numeric_leaves_zero),
        Value::Array(values) => values.iter().all(all_numeric_leaves_zero),
        _ => false,
    }
}

fn refuse_forbidden_candidate_input(value: &Value) -> Result<(), String> {
    const FORBIDDEN: [&str; 12] = [
        "scalar",
        "target_scalar",
        "expected",
        "expected_label",
        "class",
        "planted_witness",
        "factor_base_logarithms",
        "pair_table",
        "half_table",
        "truth_inventory",
        "truth_models",
        "rank_state",
    ];
    fn scan(value: &Value) -> Option<String> {
        match value {
            Value::Object(map) => map.iter().find_map(|(key, child)| {
                if FORBIDDEN.contains(&key.as_str()) {
                    Some(key.clone())
                } else {
                    scan(child)
                }
            }),
            Value::Array(values) => values.iter().find_map(scan),
            _ => None,
        }
    }
    if let Some(key) = scan(value) {
        return Err(format!("candidate relation contains forbidden key {key:?}"));
    }
    let serialized = serde_json::to_string(value).map_err(|error| error.to_string())?;
    if ["planted", "absent", "rank-"]
        .iter()
        .any(|label| serialized.contains(label))
    {
        return Err("candidate relation leaks a private target label".into());
    }
    Ok(())
}

fn render_case(
    output: &Path,
    tools: &Tools,
    phase: &str,
    case: &str,
) -> Result<Vec<FileIdentity>, String> {
    let directory = case_directory(output, phase, case);
    fs::create_dir_all(&directory)
        .map_err(|error| format!("create {}: {error}", directory.display()))?;
    let relation = relation_path(output, case);
    refuse_forbidden_candidate_input(&read_json(&relation)?)?;
    let formula = formula_path(output, phase, case);
    let manifest = formula_manifest_path(output, phase, case);
    let arguments = vec![
        "render".into(),
        relation.display().to_string(),
        formula.display().to_string(),
        manifest.display().to_string(),
    ];
    let record = run_recorded(
        output,
        &format!("render-{phase}-{case}"),
        &tools.candidate,
        &arguments,
        CONTROL_SECONDS,
    )?;
    require_success(&record)?;
    if fs::metadata(&formula)
        .map_err(|error| error.to_string())?
        .len()
        > LIMIT_BYTES
    {
        return Err(format!("{} exceeds the frozen file cap", formula.display()));
    }
    let rendered = read_json(&manifest)?;
    if !rendered
        .get("forbidden")
        .is_some_and(all_numeric_leaves_zero)
    {
        return Err("formula manifest has nonzero or missing forbidden counters".into());
    }
    Ok(vec![
        file_identity(&relation, output)?,
        file_identity(&formula, output)?,
        file_identity(&manifest, output)?,
    ])
}

fn collect_fixture_identities(output: &Path) -> Result<Vec<FileIdentity>, String> {
    let fixtures = output.join("fixtures");
    let mut paths = fs::read_dir(&fixtures)
        .map_err(|error| error.to_string())?
        .map(|entry| {
            entry
                .map(|entry| entry.path())
                .map_err(|error| error.to_string())
        })
        .collect::<Result<Vec<_>, _>>()?;
    paths.sort();
    paths
        .iter()
        .map(|path| file_identity(path, output))
        .collect()
}

fn receipt_identity(receipt: &Path, repository: &Path) -> Result<FileIdentity, String> {
    file_identity(receipt, repository)
}

fn executable_manifest(receipt: &Receipt) -> Value {
    json!({
        "candidate": receipt.builds.candidate,
        "grader": receipt.builds.grader,
        "runner": receipt.builds.runner
    })
}

fn prepare_controls(
    base_size: usize,
    repository: &Path,
    output: &Path,
    receipt_path: &Path,
) -> Result<(), String> {
    if !matches!(base_size, 8 | 16 | 32) {
        return Err("base size must be 8, 16, or 32".into());
    }
    let (receipt, tools) = load_tools(repository, receipt_path)?;
    let status = git_output(
        repository,
        &["status", "--porcelain", "--untracked-files=all"],
    )?;
    if !status.is_empty() {
        return Err("repository must be clean before registered fixture generation".into());
    }
    let receipt_relative = receipt_path
        .strip_prefix(repository)
        .map_err(|_| "executable receipt is outside the repository")?;
    git_output(
        repository,
        &[
            "ls-files",
            "--error-unmatch",
            &receipt_relative.display().to_string(),
        ],
    )?;
    fs::create_dir(output)
        .map_err(|error| format!("create fresh output {}: {error}", output.display()))?;
    fs::create_dir(output.join("fixtures")).map_err(|error| error.to_string())?;
    let fixture_arguments = vec![
        "fixtures".into(),
        base_size.to_string(),
        output.join("fixtures").display().to_string(),
    ];
    let fixture_record = run_recorded(
        output,
        "generate-fixtures",
        &tools.grader,
        &fixture_arguments,
        CONTROL_SECONDS,
    )?;
    require_success(&fixture_record)?;
    let fixture_manifest = read_json(&output.join("fixtures/fixture-manifest.json"))?;
    if fixture_manifest.get("base_size").and_then(Value::as_u64) != Some(base_size as u64)
        || fixture_manifest
            .get("projected_nonzero_distinct")
            .and_then(Value::as_u64)
            != Some(52)
    {
        return Err("fixture manifest disagrees with the corrected registered base".into());
    }
    let controls = [case_name(0), case_name(1)];
    let mut artifacts = collect_fixture_identities(output)?;
    for case in &controls {
        artifacts.extend(render_case(output, &tools, "controls", case)?);
    }
    artifacts.sort_by(|left, right| left.path.cmp(&right.path));
    artifacts.dedup_by(|left, right| left.path == right.path);
    let manifest = PreCallManifest {
        schema: "e40.m3-projected-pre-call/v1".into(),
        phase: "controls".into(),
        base_size,
        artifacts,
        candidate_visible_cases: controls.into_iter().collect(),
        solver_calls_before_manifest: 0,
        candidate_received_expected_labels: false,
        candidate_received_target_scalars: false,
        candidate_received_witnesses: false,
        candidate_received_factor_base_logs: false,
        candidate_received_pair_or_half_tables: false,
        candidate_received_truth_or_rank_state: false,
        limits: json!({
            "wall_seconds": CONTROL_SECONDS,
            "address_space_bytes": LIMIT_BYTES,
            "formula_output_bytes": LIMIT_BYTES,
            "threads": 1
        }),
        receipt: receipt_identity(receipt_path, repository)?,
        executables: executable_manifest(&receipt),
        checkpoint_s3_admitted: false,
        checkpoint_s3_skip_reason: "user requested Git-only custody".into(),
        pcc: "unverified".into(),
    };
    write_json_new(&output.join("controls_pre_call_manifest.json"), &manifest)?;
    println!(
        "PREPARED_CONTROLS B={base_size} output={}",
        output.display()
    );
    Ok(())
}

fn require_clean_tracked_custody(
    repository: &Path,
    output: &Path,
    manifest_path: &Path,
) -> Result<PreCallManifest, String> {
    let status = git_output(
        repository,
        &["status", "--porcelain", "--untracked-files=all"],
    )?;
    if !status.is_empty() {
        return Err(format!(
            "repository must be clean before calls; saw {status:?}"
        ));
    }
    let repository = fs::canonicalize(repository).map_err(|error| error.to_string())?;
    let output = fs::canonicalize(output).map_err(|error| error.to_string())?;
    let manifest_path = fs::canonicalize(manifest_path).map_err(|error| error.to_string())?;
    let tracked = |path: &Path| -> Result<(), String> {
        let relative = path
            .strip_prefix(&repository)
            .map_err(|_| format!("{} is outside repository", path.display()))?;
        git_output(
            &repository,
            &[
                "ls-files",
                "--error-unmatch",
                &relative.display().to_string(),
            ],
        )?;
        Ok(())
    };
    tracked(&manifest_path)?;
    let manifest: PreCallManifest = read_typed(&manifest_path)?;
    if manifest.solver_calls_before_manifest != 0
        || manifest.candidate_received_expected_labels
        || manifest.candidate_received_target_scalars
        || manifest.candidate_received_witnesses
        || manifest.candidate_received_factor_base_logs
        || manifest.candidate_received_pair_or_half_tables
        || manifest.candidate_received_truth_or_rank_state
        || manifest.checkpoint_s3_admitted
    {
        return Err("pre-call exclusion counters or custody mode are invalid".into());
    }
    for identity in &manifest.artifacts {
        verify_identity(identity, &output)?;
        tracked(&output.join(&identity.path))?;
    }
    verify_identity(&manifest.receipt, &repository)?;
    tracked(&repository.join(&manifest.receipt.path))?;
    Ok(manifest)
}

fn prepare_rank(
    base_size: usize,
    repository: &Path,
    output: &Path,
    receipt_path: &Path,
) -> Result<(), String> {
    let (receipt, tools) = load_tools(repository, receipt_path)?;
    let controls_summary = output.join("controls_summary.json");
    if read_json(&controls_summary)?
        .get("admitted_to_rank")
        .and_then(Value::as_bool)
        != Some(true)
    {
        return Err("controls summary does not admit the rank stream".into());
    }
    let status = git_output(
        repository,
        &["status", "--porcelain", "--untracked-files=all"],
    )?;
    if !status.is_empty() {
        return Err("repository must be clean before preparing rank formulas".into());
    }
    let mut artifacts = collect_fixture_identities(output)?;
    let mut cases = Vec::new();
    for ordinal in 2..18 {
        let case = case_name(ordinal);
        artifacts.extend(render_case(output, &tools, "rank", &case)?);
        cases.push(case);
    }
    artifacts.sort_by(|left, right| left.path.cmp(&right.path));
    artifacts.dedup_by(|left, right| left.path == right.path);
    let manifest = PreCallManifest {
        schema: "e40.m3-projected-pre-call/v1".into(),
        phase: "rank".into(),
        base_size,
        artifacts,
        candidate_visible_cases: cases,
        solver_calls_before_manifest: 0,
        candidate_received_expected_labels: false,
        candidate_received_target_scalars: false,
        candidate_received_witnesses: false,
        candidate_received_factor_base_logs: false,
        candidate_received_pair_or_half_tables: false,
        candidate_received_truth_or_rank_state: false,
        limits: json!({
            "wall_seconds_per_target": RANK_SECONDS,
            "address_space_bytes": LIMIT_BYTES,
            "formula_output_bytes": LIMIT_BYTES,
            "threads": 1
        }),
        receipt: receipt_identity(receipt_path, repository)?,
        executables: executable_manifest(&receipt),
        checkpoint_s3_admitted: false,
        checkpoint_s3_skip_reason: "user requested Git-only custody".into(),
        pcc: "unverified".into(),
    };
    write_json_new(&output.join("rank_pre_call_manifest.json"), &manifest)?;
    println!("PREPARED_RANK B={base_size} output={}", output.display());
    Ok(())
}

#[derive(Clone, Debug, Serialize)]
struct SolverOutcome {
    case: String,
    backend: String,
    command_record: String,
    timed_out: bool,
    exit_code: Option<i32>,
    signal: Option<i32>,
    status: String,
    terminal_solver_status: Option<String>,
    projected_models: Option<usize>,
    solve_calls: Option<u64>,
    conflicts: Option<i64>,
    decisions: Option<i64>,
    propagations: Option<i64>,
    restarts: Option<i64>,
    process_cpu_ns: Option<u128>,
    candidate_peak_rss_bytes: Option<u64>,
    sampled_peak_rss_bytes: Option<u64>,
    result: Option<FileIdentity>,
    forbidden_counters_zero: Option<bool>,
    projected_duplicates_zero: Option<bool>,
    candidate_rows_are_truth_subset: Option<bool>,
    complete_set_matches_truth: Option<bool>,
    invalidator: Option<String>,
}

fn json_i64(value: &Value, key: &str) -> Option<i64> {
    value.get(key).and_then(Value::as_i64)
}

fn candidate_witnesses(value: &Value) -> Result<Vec<Witness>, String> {
    value
        .get("models")
        .and_then(Value::as_array)
        .ok_or("candidate result omits models")?
        .iter()
        .map(|model| {
            serde_json::from_value::<Witness>(
                model
                    .get("witness")
                    .cloned()
                    .ok_or("candidate model omits witness")?,
            )
            .map_err(|error| error.to_string())
        })
        .collect()
}

fn grade_witnesses(value: &Value, key: &str) -> Result<Vec<Witness>, String> {
    value
        .get(key)
        .and_then(Value::as_array)
        .ok_or_else(|| format!("grade omits {key}"))?
        .iter()
        .cloned()
        .map(|row| serde_json::from_value(row).map_err(|error| error.to_string()))
        .collect()
}

fn run_candidate(
    output: &Path,
    tools: &Tools,
    phase: &str,
    case: &str,
    backend: &str,
    seconds: u64,
) -> Result<SolverOutcome, String> {
    let result_directory = output.join(format!("{phase}_results"));
    fs::create_dir_all(&result_directory).map_err(|error| error.to_string())?;
    let result_path = result_directory.join(format!("{case}-{backend}.json"));
    let arguments = vec![
        "solve".into(),
        backend.into(),
        relation_path(output, case).display().to_string(),
        formula_path(output, phase, case).display().to_string(),
        seconds.to_string(),
        result_path.display().to_string(),
    ];
    let name = format!("solve-{phase}-{case}-{backend}");
    let record = run_recorded(output, &name, &tools.candidate, &arguments, seconds)?;
    let record_path = format!("commands/{name}.record.json");
    let mut outcome = SolverOutcome {
        case: case.into(),
        backend: backend.into(),
        command_record: record_path,
        timed_out: record.timed_out,
        exit_code: record.exit_code,
        signal: record.signal,
        status: if record.timed_out {
            "unknown-wall-timeout".into()
        } else {
            "invalidator-no-result".into()
        },
        terminal_solver_status: None,
        projected_models: None,
        solve_calls: None,
        conflicts: None,
        decisions: None,
        propagations: None,
        restarts: None,
        process_cpu_ns: None,
        candidate_peak_rss_bytes: None,
        sampled_peak_rss_bytes: record.sampled_peak_rss_bytes,
        result: None,
        forbidden_counters_zero: None,
        projected_duplicates_zero: None,
        candidate_rows_are_truth_subset: None,
        complete_set_matches_truth: None,
        invalidator: None,
    };
    if record.timed_out {
        return Ok(outcome);
    }
    if record.exit_code != Some(0) {
        outcome.invalidator = Some(format!(
            "candidate exited {:?} with signal {:?}",
            record.exit_code, record.signal
        ));
        return Ok(outcome);
    }
    let value = read_json(&result_path)?;
    let forbidden_zero = value.get("forbidden").is_some_and(all_numeric_leaves_zero);
    let duplicates_zero = value.get("projected_duplicates").and_then(Value::as_u64) == Some(0);
    let result_backend = value.get("backend").and_then(Value::as_str);
    if result_backend != Some(backend) {
        outcome.invalidator = Some("candidate result backend mismatch".into());
    } else if !forbidden_zero {
        outcome.invalidator = Some("candidate forbidden counter is nonzero or missing".into());
    } else if !duplicates_zero {
        outcome.invalidator = Some("candidate returned duplicate projected models".into());
    }
    outcome.status = value
        .get("status")
        .and_then(Value::as_str)
        .unwrap_or("invalidator-malformed-status")
        .into();
    outcome.terminal_solver_status = value
        .get("terminal_solver_status")
        .and_then(Value::as_str)
        .map(str::to_owned);
    outcome.projected_models = value
        .get("projected_models")
        .and_then(Value::as_u64)
        .map(|count| count as usize);
    outcome.solve_calls = value.get("solve_calls").and_then(Value::as_u64);
    outcome.conflicts = json_i64(&value, "conflicts");
    outcome.decisions = json_i64(&value, "decisions");
    outcome.propagations = json_i64(&value, "propagations");
    outcome.restarts = json_i64(&value, "restarts");
    outcome.process_cpu_ns = value
        .get("process_cpu_ns")
        .and_then(Value::as_u64)
        .map(u128::from);
    outcome.candidate_peak_rss_bytes = value.get("peak_rss_bytes").and_then(Value::as_u64);
    outcome.result = Some(file_identity(&result_path, output)?);
    outcome.forbidden_counters_zero = Some(forbidden_zero);
    outcome.projected_duplicates_zero = Some(duplicates_zero);
    Ok(outcome)
}

fn grade_case(output: &Path, tools: &Tools, phase: &str, case: &str) -> Result<Value, String> {
    let grades = output.join(format!("{phase}_grades"));
    fs::create_dir_all(&grades).map_err(|error| error.to_string())?;
    let grade_path = grades.join(format!("{case}.json"));
    let arguments = vec![
        "grade".into(),
        relation_path(output, case).display().to_string(),
        grade_path.display().to_string(),
    ];
    let record = run_recorded(
        output,
        &format!("grade-{phase}-{case}"),
        &tools.grader,
        &arguments,
        CONTROL_SECONDS,
    )?;
    require_success(&record)?;
    let value = read_json(&grade_path)?;
    if value.get("sets_equal").and_then(Value::as_bool) != Some(true)
        || value.get("every_row_replayed").and_then(Value::as_bool) != Some(true)
    {
        return Err(format!("independent grade failed for {case}"));
    }
    Ok(value)
}

fn compare_outcome(
    output: &Path,
    outcome: &mut SolverOutcome,
    grade: &Value,
) -> Result<(), String> {
    let Some(identity) = &outcome.result else {
        return Ok(());
    };
    let candidate = read_json(&output.join(&identity.path))?;
    let candidate_rows = candidate_witnesses(&candidate)?;
    let truth_rows = grade_witnesses(grade, "truth_rows")?;
    let candidate_set = candidate_rows.iter().cloned().collect::<BTreeSet<_>>();
    let truth_set = truth_rows.iter().cloned().collect::<BTreeSet<_>>();
    let subset = candidate_set.is_subset(&truth_set) && candidate_set.len() == candidate_rows.len();
    outcome.candidate_rows_are_truth_subset = Some(subset);
    if !subset {
        outcome.invalidator =
            Some("candidate model is duplicate or outside exhaustive truth".into());
    }
    if outcome.status == "exhausted" {
        let complete = outcome.terminal_solver_status.as_deref() == Some("unsat")
            && candidate_set == truth_set
            && outcome.projected_models == Some(truth_set.len());
        outcome.complete_set_matches_truth = Some(complete);
        if !complete {
            outcome.invalidator = Some("claimed exhaustion differs from exhaustive truth".into());
        }
    }
    Ok(())
}

fn artifact_inventory(root: &Path) -> Result<Vec<FileIdentity>, String> {
    fn visit(directory: &Path, paths: &mut Vec<PathBuf>) -> Result<(), String> {
        for entry in fs::read_dir(directory).map_err(|error| error.to_string())? {
            let path = entry.map_err(|error| error.to_string())?.path();
            if path.is_dir() {
                visit(&path, paths)?;
            } else if !matches!(
                path.file_name().and_then(|name| name.to_str()),
                Some("controls_post_call_manifest.json" | "rank_post_call_manifest.json")
            ) {
                paths.push(path);
            }
        }
        Ok(())
    }
    let mut paths = Vec::new();
    visit(root, &mut paths)?;
    paths.sort();
    paths.iter().map(|path| file_identity(path, root)).collect()
}

fn write_post_call(output: &Path, phase: &str, head: &str) -> Result<(), String> {
    write_json_new(
        &output.join(format!("{phase}_post_call_manifest.json")),
        &json!({
            "schema": "e40.m3-projected-post-call/v1",
            "phase": phase,
            "launch_git_commit": head,
            "artifacts": artifact_inventory(output)?,
            "checkpoint_s3_admitted": false,
            "checkpoint_s3_skip_reason": "user requested Git-only custody",
            "pcc": "unverified"
        }),
    )
}

fn run_controls(
    base_size: usize,
    repository: &Path,
    output: &Path,
    receipt_path: &Path,
) -> Result<(), String> {
    let (_, tools) = load_tools(repository, receipt_path)?;
    let manifest = require_clean_tracked_custody(
        repository,
        output,
        &output.join("controls_pre_call_manifest.json"),
    )?;
    if manifest.phase != "controls" || manifest.base_size != base_size {
        return Err("controls pre-call manifest disagrees with invocation".into());
    }
    if manifest.receipt != receipt_identity(receipt_path, repository)? {
        return Err("controls pre-call manifest names a different receipt".into());
    }
    let head = git_output(repository, &["rev-parse", "HEAD"])?;
    let mut outcomes = Vec::new();
    let sequence = if base_size == 8 {
        vec![
            (case_name(0), "cadical"),
            (case_name(1), "cadical"),
            (case_name(0), "cms"),
            (case_name(1), "cms"),
        ]
    } else {
        vec![(case_name(0), "cadical"), (case_name(1), "cadical")]
    };
    let mut invalidated = false;
    for (case, backend) in sequence {
        if invalidated {
            break;
        }
        let outcome = run_candidate(output, &tools, "controls", &case, backend, CONTROL_SECONDS)?;
        invalidated = outcome.invalidator.is_some();
        outcomes.push(outcome);
    }
    let mut grades = HashMap::new();
    if !invalidated {
        // Truth and native rows are created only after every candidate child
        // in the frozen sequence has exited.
        for case in [case_name(0), case_name(1)] {
            grades.insert(case.clone(), grade_case(output, &tools, "controls", &case)?);
        }
        for outcome in &mut outcomes {
            compare_outcome(output, outcome, &grades[&outcome.case])?;
            invalidated |= outcome.invalidator.is_some();
        }
    }
    let solver_complete = !invalidated
        && outcomes.len() == if base_size == 8 { 4 } else { 2 }
        && outcomes.iter().all(|outcome| {
            outcome.status == "exhausted"
                && outcome.complete_set_matches_truth == Some(true)
                && outcome.forbidden_counters_zero == Some(true)
                && outcome.projected_duplicates_zero == Some(true)
        });
    let summary = json!({
        "schema": "e40.m3-projected-controls-summary/v1",
        "base_size": base_size,
        "launch_git_commit": head,
        "outcomes": outcomes,
        "truth_disclosed_after_candidate_exit": !invalidated || !grades.is_empty(),
        "invalidated": invalidated,
        "solver_complete": solver_complete,
        "admitted_to_rank": solver_complete,
        "decision": if invalidated {
            "invalidated-no-scientific-classification"
        } else if solver_complete {
            "controls-complete"
        } else {
            "direct-projected-allsat-rejected-or-censored"
        },
        "pcc": "unverified"
    });
    write_json_new(&output.join("controls_summary.json"), &summary)?;
    write_post_call(output, "controls", &head)?;
    println!(
        "{}",
        serde_json::to_string_pretty(&summary).map_err(|error| error.to_string())?
    );
    if invalidated {
        return Err("global invalidator fired; artifacts preserved".into());
    }
    Ok(())
}

#[derive(Clone, Debug, Default, Serialize)]
struct FieldOperations {
    additions: u64,
    multiplications: u64,
    inversions: u64,
    row_cells: u64,
}

#[derive(Clone, Debug)]
struct Eliminator {
    pivots: Vec<Option<Vec<u64>>>,
    rank: usize,
    operations: FieldOperations,
}

impl Eliminator {
    fn new(columns: usize) -> Self {
        Self {
            pivots: vec![None; columns],
            rank: 0,
            operations: FieldOperations::default(),
        }
    }

    fn inverse(value: u64) -> u64 {
        let mut result = 1_u64;
        let mut base = value;
        let mut exponent = R - 2;
        while exponent != 0 {
            if exponent & 1 != 0 {
                result = result * base % R;
            }
            base = base * base % R;
            exponent >>= 1;
        }
        result
    }

    fn insert(&mut self, mut row: Vec<u64>) -> Result<bool, String> {
        if row.len() != self.pivots.len() {
            return Err("rank row width mismatch".into());
        }
        for column in 0..row.len() {
            if row[column] == 0 {
                continue;
            }
            if let Some(pivot) = &self.pivots[column] {
                let factor = row[column];
                for entry in column..row.len() {
                    self.operations.multiplications += 1;
                    self.operations.additions += 1;
                    self.operations.row_cells += 1;
                    row[entry] = (row[entry] + R - factor * pivot[entry] % R) % R;
                }
            } else {
                let inverse = Self::inverse(row[column]);
                self.operations.inversions += 1;
                for value in &mut row[column..] {
                    self.operations.multiplications += 1;
                    self.operations.row_cells += 1;
                    *value = *value * inverse % R;
                }
                self.pivots[column] = Some(row);
                self.rank += 1;
                return Ok(true);
            }
        }
        Ok(false)
    }
}

fn coefficient_row(witness: &Witness, base_size: usize, scalar: Option<u64>) -> Vec<u64> {
    let mut row = vec![0; base_size + usize::from(scalar.is_some())];
    for slot in 0..3 {
        row[witness.indices[slot]] = if witness.signs[slot] { R - 1 } else { 1 };
    }
    if let Some(scalar) = scalar {
        row[base_size] = scalar % R;
    }
    row
}

fn operations_delta(after: &FieldOperations, before: &FieldOperations) -> FieldOperations {
    FieldOperations {
        additions: after.additions - before.additions,
        multiplications: after.multiplications - before.multiplications,
        inversions: after.inversions - before.inversions,
        row_cells: after.row_cells - before.row_cells,
    }
}

fn insert_target_rows(
    base: &mut Eliminator,
    augmented: &mut Eliminator,
    rows: &[Witness],
    base_size: usize,
    scalar: u64,
) -> Result<Value, String> {
    let rank_before = base.rank;
    let augmented_before = augmented.rank;
    let operations_before = base.operations.clone();
    let augmented_operations_before = augmented.operations.clone();
    let mut first_rank_gain = None;
    let mut dependent_rows = 0;
    for (ordinal, witness) in rows.iter().enumerate() {
        let increased = base.insert(coefficient_row(witness, base_size, None))?;
        augmented.insert(coefficient_row(witness, base_size, Some(scalar)))?;
        if increased && first_rank_gain.is_none() {
            first_rank_gain = Some(ordinal + 1);
        }
        dependent_rows += usize::from(!increased);
    }
    Ok(json!({
        "rows": rows.len(),
        "rank_before": rank_before,
        "rank_after": base.rank,
        "augmented_rank_before": augmented_before,
        "augmented_rank_after": augmented.rank,
        "rank_gain": base.rank - rank_before,
        "dependent_rows": dependent_rows,
        "first_rank_increasing_row": first_rank_gain,
        "operations": operations_delta(&base.operations, &operations_before),
        "augmented_operations": operations_delta(
            &augmented.operations,
            &augmented_operations_before
        )
    }))
}

fn target_scalars_by_case(fixture: &Value) -> Result<HashMap<String, u64>, String> {
    fixture
        .get("targets")
        .and_then(Value::as_array)
        .ok_or("fixture manifest omits targets")?
        .iter()
        .map(|target| {
            let case = target
                .get("public_case")
                .and_then(Value::as_str)
                .ok_or("target omits public_case")?
                .to_owned();
            let scalar = target
                .get("scalar")
                .and_then(Value::as_u64)
                .ok_or("target omits scalar")?;
            Ok((case, scalar))
        })
        .collect()
}

fn run_rank(
    base_size: usize,
    repository: &Path,
    output: &Path,
    receipt_path: &Path,
) -> Result<(), String> {
    let (_, tools) = load_tools(repository, receipt_path)?;
    let manifest = require_clean_tracked_custody(
        repository,
        output,
        &output.join("rank_pre_call_manifest.json"),
    )?;
    if manifest.phase != "rank" || manifest.base_size != base_size {
        return Err("rank pre-call manifest disagrees with invocation".into());
    }
    if manifest.receipt != receipt_identity(receipt_path, repository)? {
        return Err("rank pre-call manifest names a different receipt".into());
    }
    let expected_cases = (2..18).map(case_name).collect::<Vec<_>>();
    if manifest.candidate_visible_cases != expected_cases {
        return Err("rank pre-call case order mismatch".into());
    }
    let head = git_output(repository, &["rev-parse", "HEAD"])?;
    let mut outcomes = Vec::new();
    let mut invalidated = false;
    for case in &expected_cases {
        if invalidated {
            break;
        }
        let outcome = run_candidate(output, &tools, "rank", case, "cadical", RANK_SECONDS)?;
        invalidated = outcome.invalidator.is_some();
        outcomes.push(outcome);
    }

    let mut grades = HashMap::new();
    let mut candidate_rank = Eliminator::new(base_size);
    let mut candidate_augmented = Eliminator::new(base_size + 1);
    let mut native_rank = Eliminator::new(base_size);
    let mut native_augmented = Eliminator::new(base_size + 1);
    let mut target_rank_records = Vec::new();
    if !invalidated {
        // Private labels, scalars and truth are read only after all matching
        // candidate children have exited.
        let fixture = read_json(&output.join("fixtures/fixture-manifest.json"))?;
        let scalars = target_scalars_by_case(&fixture)?;
        for case in &expected_cases {
            grades.insert(case.clone(), grade_case(output, &tools, "rank", case)?);
        }
        for outcome in &mut outcomes {
            let grade = &grades[&outcome.case];
            compare_outcome(output, outcome, grade)?;
            invalidated |= outcome.invalidator.is_some();
            let candidate_rows = if let Some(identity) = &outcome.result {
                candidate_witnesses(&read_json(&output.join(&identity.path))?)?
            } else {
                Vec::new()
            };
            let native_rows = grade_witnesses(grade, "native_rows")?;
            let scalar = *scalars
                .get(&outcome.case)
                .ok_or("fixture omits rank target scalar")?;
            let candidate_record = insert_target_rows(
                &mut candidate_rank,
                &mut candidate_augmented,
                &candidate_rows,
                base_size,
                scalar,
            )?;
            let native_record = insert_target_rows(
                &mut native_rank,
                &mut native_augmented,
                &native_rows,
                base_size,
                scalar,
            )?;
            target_rank_records.push(json!({
                "case": outcome.case,
                "scalar_disclosed_after_candidate_exit": scalar,
                "candidate": candidate_record,
                "native": native_record
            }));
        }
    }
    if candidate_rank.rank != candidate_augmented.rank || native_rank.rank != native_augmented.rank
    {
        invalidated = true;
    }
    let solver_complete = !invalidated
        && outcomes.len() == 16
        && outcomes.iter().all(|outcome| {
            outcome.status == "exhausted"
                && outcome.complete_set_matches_truth == Some(true)
                && outcome.forbidden_counters_zero == Some(true)
                && outcome.projected_duplicates_zero == Some(true)
        });
    let candidate_cpu_ns = outcomes
        .iter()
        .filter_map(|outcome| outcome.process_cpu_ns)
        .sum::<u128>();
    let native_wall_ns = grades
        .values()
        .filter_map(|grade| grade.get("native_wall_ns").and_then(Value::as_u64))
        .map(u128::from)
        .sum::<u128>();
    let summary = json!({
        "schema": "e40.m3-projected-rank-summary/v1",
        "base_size": base_size,
        "launch_git_commit": head,
        "outcomes": outcomes,
        "targets": target_rank_records,
        "candidate_rank": candidate_rank.rank,
        "candidate_augmented_rank": candidate_augmented.rank,
        "native_rank": native_rank.rank,
        "native_augmented_rank": native_augmented.rank,
        "candidate_rank_operations": candidate_rank.operations,
        "candidate_augmented_rank_operations": candidate_augmented.operations,
        "native_rank_operations": native_rank.operations,
        "native_augmented_rank_operations": native_augmented.operations,
        "candidate_process_cpu_ns": candidate_cpu_ns,
        "native_query_wall_ns": native_wall_ns,
        "solver_complete": solver_complete,
        "invalidated": invalidated,
        "admitted_to_next_rung": solver_complete,
        "decision": if invalidated {
            "invalidated-no-scientific-classification"
        } else if solver_complete {
            "rank-stream-complete"
        } else {
            "direct-projected-allsat-rejected-or-censored"
        },
        "pcc": "unverified"
    });
    write_json_new(&output.join("rank_summary.json"), &summary)?;
    write_post_call(output, "rank", &head)?;
    println!(
        "{}",
        serde_json::to_string_pretty(&summary).map_err(|error| error.to_string())?
    );
    if invalidated {
        return Err("global invalidator fired; artifacts preserved".into());
    }
    Ok(())
}

fn parse_base(value: &str) -> Result<usize, String> {
    let base = value.parse::<usize>().map_err(|_| "B must be an integer")?;
    if matches!(base, 8 | 16 | 32) {
        Ok(base)
    } else {
        Err("B must be 8, 16, or 32".into())
    }
}

fn usage() -> String {
    [
        "usage:",
        "  m3-runner prepare-controls B REPOSITORY NEW_OUTPUT RECEIPT",
        "  m3-runner run-controls B REPOSITORY OUTPUT RECEIPT",
        "  m3-runner prepare-rank B REPOSITORY OUTPUT RECEIPT",
        "  m3-runner run-rank B REPOSITORY OUTPUT RECEIPT",
    ]
    .join("\n")
}

fn run() -> Result<(), String> {
    let arguments = env::args().collect::<Vec<_>>();
    if arguments.len() != 6 {
        return Err(usage());
    }
    let command = arguments[1].as_str();
    let base_size = parse_base(&arguments[2])?;
    let repository = fs::canonicalize(&arguments[3])
        .map_err(|error| format!("canonicalize repository: {error}"))?;
    let output = PathBuf::from(&arguments[4]);
    let receipt = fs::canonicalize(&arguments[5])
        .map_err(|error| format!("canonicalize receipt: {error}"))?;
    match command {
        "prepare-controls" => prepare_controls(base_size, &repository, &output, &receipt),
        "run-controls" => run_controls(base_size, &repository, &output, &receipt),
        "prepare-rank" => prepare_rank(base_size, &repository, &output, &receipt),
        "run-rank" => run_rank(base_size, &repository, &output, &receipt),
        _ => Err(usage()),
    }
}

fn main() {
    if let Err(error) = run() {
        eprintln!("m3-runner: {error}");
        std::process::exit(2);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn public_case_names_do_not_reveal_target_roles() {
        for ordinal in 0..18 {
            let case = case_name(ordinal);
            assert!(!case.contains("planted"));
            assert!(!case.contains("absent"));
            assert!(!case.contains("rank"));
        }
    }

    #[test]
    fn deterministic_elimination_detects_rank_and_dependence() {
        let mut elimination = Eliminator::new(3);
        assert!(elimination.insert(vec![1, 0, 1]).unwrap());
        assert!(elimination.insert(vec![0, 1, 1]).unwrap());
        assert!(!elimination.insert(vec![1, 1, 2]).unwrap());
        assert_eq!(elimination.rank, 2);
        assert_eq!(elimination.operations.inversions, 2);
    }

    #[test]
    fn forbidden_candidate_metadata_is_detected() {
        assert!(refuse_forbidden_candidate_input(&json!({
            "case_id": "case-00",
            "target_scalar": 7
        }))
        .is_err());
        assert!(refuse_forbidden_candidate_input(&json!({
            "case_id": "e40-planted"
        }))
        .is_err());
    }
}

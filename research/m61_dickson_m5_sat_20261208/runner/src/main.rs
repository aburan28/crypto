use serde::Serialize;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::env;
use std::fs::{self, OpenOptions};
use std::io::Write;
use std::os::unix::process::{CommandExt, ExitStatusExt};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::thread;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

const LIMIT_BYTES: u64 = 2_147_483_648;
const LIMIT_SECONDS: u64 = 120;
const CMS_CONFLICT_LIMIT: &str = "9223372036854775807";

#[derive(Clone, Copy)]
struct Cell {
    gate: &'static str,
    p: u64,
    degree: u64,
    target_a: (u64, u64),
    target_b: (u64, u64),
    prerequisite: Option<&'static str>,
}

#[cfg(not(feature = "cnf-b16"))]
const CELLS: [Cell; 4] = [
    Cell {
        gate: "G0",
        p: 8191,
        degree: 8,
        target_a: (7706, 1806),
        target_b: (0, 2791),
        prerequisite: None,
    },
    Cell {
        gate: "G1",
        p: 8191,
        degree: 16,
        target_a: (1283, 3333),
        target_b: (1, 1857),
        prerequisite: Some("G0"),
    },
    Cell {
        gate: "G2",
        p: 131071,
        degree: 16,
        target_a: (79498, 55590),
        target_b: (0, 81538),
        prerequisite: Some("G1"),
    },
    Cell {
        gate: "G3",
        p: 131071,
        degree: 32,
        target_a: (48707, 113968),
        target_b: (0, 81538),
        prerequisite: Some("G2"),
    },
];

#[cfg(feature = "cnf-b16")]
const CELLS: [Cell; 1] = [Cell {
    gate: "B16",
    p: 8191,
    degree: 16,
    target_a: (1283, 3333),
    target_b: (1, 1857),
    prerequisite: None,
}];

#[cfg(not(feature = "cnf-b16"))]
const SOLVER_SEQUENCE: [(&str, &str); 6] = [
    ("case-a", "cadical-cnf"),
    ("case-b", "cms-xnf"),
    ("case-a", "cms-cnf"),
    ("case-b", "cadical-cnf"),
    ("case-a", "cms-xnf"),
    ("case-b", "cms-cnf"),
];

#[cfg(feature = "cnf-b16")]
const SOLVER_SEQUENCE: [(&str, &str); 4] = [
    ("case-a", "cadical-cnf"),
    ("case-b", "cms-cnf"),
    ("case-a", "cms-cnf"),
    ("case-b", "cadical-cnf"),
];

#[derive(Clone)]
struct Tool {
    path: PathBuf,
    sha256: String,
    bytes: u64,
}

struct Tools {
    generator: Tool,
    grader: Tool,
    wrapper: Tool,
    cadical: Tool,
    drat_trim: Tool,
}

#[derive(Clone, Debug, Serialize)]
struct FileIdentity {
    path: String,
    bytes: u64,
    sha256: String,
}

#[derive(Clone, Debug, Serialize)]
struct CommandRecord {
    schema: &'static str,
    name: String,
    program: String,
    arguments: Vec<String>,
    started_unix_ms: u128,
    wall_ms: u128,
    timeout_seconds: u64,
    address_space_limit_bytes: u64,
    file_size_limit_bytes: u64,
    timed_out: bool,
    exit_code: Option<i32>,
    signal: Option<i32>,
    sampled_peak_rss_bytes: Option<u64>,
    user_cpu_seconds: Option<f64>,
    system_cpu_seconds: Option<f64>,
    stdout: FileIdentity,
    stderr: FileIdentity,
    pcc: &'static str,
}

#[derive(Clone, Debug, Serialize)]
struct ArmOutcome {
    case: String,
    backend: String,
    status: String,
    command_record: String,
    model_verified: bool,
    model_verification_record: Option<String>,
    proof_checked: bool,
    proof_check_timed_out: bool,
    proof_sha256: Option<String>,
    proof_checker_record: Option<String>,
    forbidden_counters_zero: bool,
    timed_out: bool,
    memory_refusal: bool,
    conflicts: Option<u64>,
    decisions: Option<u64>,
    propagations: Option<u64>,
    restarts: Option<u64>,
    learned_clauses: Option<u64>,
    solver_reported_wall_ms: Option<f64>,
    solver_reported_peak_rss_bytes: Option<u64>,
}

struct CaseFiles {
    key: &'static str,
    relation: PathBuf,
    cnf: PathBuf,
    #[cfg(not(feature = "cnf-b16"))]
    xnf: PathBuf,
    cnf_manifest: PathBuf,
    #[cfg(not(feature = "cnf-b16"))]
    xnf_manifest: PathBuf,
    semantic_bits: usize,
}

fn digest(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

fn file_identity(path: &Path, base: &Path) -> Result<FileIdentity, String> {
    let bytes = fs::read(path).map_err(|error| format!("read {}: {error}", path.display()))?;
    let relative = path.strip_prefix(base).unwrap_or(path);
    Ok(FileIdentity {
        path: relative.display().to_string(),
        bytes: bytes.len() as u64,
        sha256: digest(&bytes),
    })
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

fn read_json(path: &Path) -> Result<Value, String> {
    let bytes = fs::read(path).map_err(|error| format!("read {}: {error}", path.display()))?;
    serde_json::from_slice(&bytes).map_err(|error| format!("parse {}: {error}", path.display()))
}

fn json_string(value: &Value, pointer: &str) -> Result<String, String> {
    value
        .pointer(pointer)
        .and_then(Value::as_str)
        .map(str::to_owned)
        .ok_or_else(|| format!("missing string at JSON pointer {pointer}"))
}

fn json_u64(value: &Value, pointer: &str) -> Result<u64, String> {
    value
        .pointer(pointer)
        .and_then(Value::as_u64)
        .ok_or_else(|| format!("missing integer at JSON pointer {pointer}"))
}

fn receipt_tool(receipt: &Value, pointer: &str, repository: &Path) -> Result<Tool, String> {
    let raw_path = json_string(receipt, &format!("{pointer}/path"))?;
    let path = if Path::new(&raw_path).is_absolute() {
        PathBuf::from(raw_path)
    } else {
        repository.join(raw_path)
    };
    Ok(Tool {
        path,
        sha256: json_string(receipt, &format!("{pointer}/sha256"))?,
        bytes: json_u64(receipt, &format!("{pointer}/bytes"))?,
    })
}

fn verify_tool(name: &str, tool: &Tool) -> Result<(), String> {
    let metadata = fs::metadata(&tool.path)
        .map_err(|error| format!("stat {name} {}: {error}", tool.path.display()))?;
    if metadata.len() != tool.bytes {
        return Err(format!(
            "{name} has {} bytes; expected {}",
            metadata.len(),
            tool.bytes
        ));
    }
    let actual = digest(
        &fs::read(&tool.path)
            .map_err(|error| format!("read {name} {}: {error}", tool.path.display()))?,
    );
    if actual != tool.sha256 {
        return Err(format!(
            "{name} digest mismatch: saw {actual}, expected {}",
            tool.sha256
        ));
    }
    Ok(())
}

fn load_tools(
    repository: &Path,
    toolchain_receipt_path: &Path,
    runner_receipt_path: &Path,
) -> Result<Tools, String> {
    let toolchain = read_json(toolchain_receipt_path)?;
    let runner = read_json(runner_receipt_path)?;
    let tools = Tools {
        generator: receipt_tool(&toolchain, "/builds/generator", repository)?,
        grader: receipt_tool(&runner, "/builds/grader", repository)?,
        wrapper: receipt_tool(&toolchain, "/builds/external_wrapper", repository)?,
        cadical: receipt_tool(&toolchain, "/builds/cadical", repository)?,
        drat_trim: receipt_tool(&toolchain, "/builds/drat_trim", repository)?,
    };
    for (name, tool) in [
        ("generator", &tools.generator),
        ("grader", &tools.grader),
        ("external wrapper", &tools.wrapper),
        ("CaDiCaL", &tools.cadical),
        ("drat-trim", &tools.drat_trim),
    ] {
        verify_tool(name, tool)?;
    }
    let runner_tool = receipt_tool(&runner, "/builds/runner", repository)?;
    verify_tool("runner", &runner_tool)?;
    let current =
        env::current_exe().map_err(|error| format!("resolve current executable: {error}"))?;
    let current = fs::canonicalize(current).map_err(|error| error.to_string())?;
    let expected = fs::canonicalize(runner_tool.path).map_err(|error| error.to_string())?;
    if current != expected {
        return Err(format!(
            "running {} but receipt admits {}",
            current.display(),
            expected.display()
        ));
    }
    Ok(tools)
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
    let kib = line.split_whitespace().nth(1)?.parse::<u64>().ok()?;
    kib.checked_mul(1024)
}

fn run_recorded(
    output: &Path,
    name: &str,
    program: &Path,
    arguments: &[String],
) -> Result<(CommandRecord, PathBuf), String> {
    let commands = output.join("commands");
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
    // SAFETY: this closure executes after fork and before exec, calls only
    // async-signal-safe setrlimit operations, and captures no mutable state.
    unsafe {
        command.pre_exec(|| {
            let address = libc::rlimit {
                rlim_cur: LIMIT_BYTES as libc::rlim_t,
                rlim_max: LIMIT_BYTES as libc::rlim_t,
            };
            let file = libc::rlimit {
                rlim_cur: LIMIT_BYTES as libc::rlim_t,
                rlim_max: LIMIT_BYTES as libc::rlim_t,
            };
            let core = libc::rlimit {
                rlim_cur: 0,
                rlim_max: 0,
            };
            if libc::setrlimit(libc::RLIMIT_AS, &address) != 0
                || libc::setrlimit(libc::RLIMIT_FSIZE, &file) != 0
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
    let mut sampled_peak_rss_bytes = None;
    let mut timed_out = false;
    let status = loop {
        if let Some(rss) = process_rss_bytes(child.id()) {
            sampled_peak_rss_bytes = Some(sampled_peak_rss_bytes.unwrap_or(0).max(rss));
        }
        if let Some(status) = child.try_wait().map_err(|error| error.to_string())? {
            break status;
        }
        if started.elapsed() >= Duration::from_secs(LIMIT_SECONDS) {
            timed_out = true;
            child
                .kill()
                .map_err(|error| format!("kill timed-out {name}: {error}"))?;
            break child.wait().map_err(|error| error.to_string())?;
        }
        thread::sleep(Duration::from_millis(10));
    };
    let record = CommandRecord {
        schema: if cfg!(feature = "cnf-b16") {
            "e40.m5-cnf-b16-command/v1"
        } else {
            "e40.m5-selector-command/v1"
        },
        name: name.to_owned(),
        program: program.display().to_string(),
        arguments: arguments.to_vec(),
        started_unix_ms,
        wall_ms: started.elapsed().as_millis(),
        timeout_seconds: LIMIT_SECONDS,
        address_space_limit_bytes: LIMIT_BYTES,
        file_size_limit_bytes: LIMIT_BYTES,
        timed_out,
        exit_code: status.code(),
        signal: status.signal(),
        sampled_peak_rss_bytes,
        user_cpu_seconds: None,
        system_cpu_seconds: None,
        stdout: file_identity(&stdout_path, output)?,
        stderr: file_identity(&stderr_path, output)?,
        pcc: "unverified",
    };
    let record_path = commands.join(format!("{name}.record.json"));
    write_json_new(&record_path, &record)?;
    Ok((record, record_path))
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

fn command_path(path: &Path) -> String {
    path.display().to_string()
}

fn generate_case(
    output: &Path,
    tools: &Tools,
    cell: Cell,
    key: &'static str,
    target: (u64, u64),
) -> Result<CaseFiles, String> {
    let directory = output.join(key);
    fs::create_dir(&directory)
        .map_err(|error| format!("create {}: {error}", directory.display()))?;
    let relation = directory.join("relation.json");
    let cnf = directory.join("formula.cnf");
    #[cfg(not(feature = "cnf-b16"))]
    let xnf = directory.join("formula.xnf");
    let cnf_manifest = directory.join("formula.cnf.manifest.json");
    #[cfg(not(feature = "cnf-b16"))]
    let xnf_manifest = directory.join("formula.xnf.manifest.json");

    let generate = vec![
        "generate".into(),
        cell.p.to_string(),
        cell.degree.to_string(),
        target.0.to_string(),
        target.1.to_string(),
        command_path(&relation),
    ];
    let (record, _) = run_recorded(
        output,
        &format!("generate-{key}"),
        &tools.generator.path,
        &generate,
    )?;
    require_success(&record)?;
    #[cfg(feature = "cnf-b16")]
    let renderings = vec![("cnf", &cnf, &cnf_manifest)];
    #[cfg(not(feature = "cnf-b16"))]
    let renderings = vec![("cnf", &cnf, &cnf_manifest), ("xnf", &xnf, &xnf_manifest)];
    for (rendering, formula, manifest) in renderings {
        let arguments = vec![
            "encode".into(),
            command_path(&relation),
            rendering.into(),
            command_path(formula),
            command_path(manifest),
        ];
        let (record, _) = run_recorded(
            output,
            &format!("encode-{key}-{rendering}"),
            &tools.generator.path,
            &arguments,
        )?;
        require_success(&record)?;
        if fs::metadata(formula)
            .map_err(|error| error.to_string())?
            .len()
            > LIMIT_BYTES
        {
            return Err(format!("{} exceeds formula cap", formula.display()));
        }
        let verify = vec![
            "verify-formula".into(),
            command_path(&relation),
            rendering.into(),
            command_path(formula),
        ];
        let (record, _) = run_recorded(
            output,
            &format!("verify-formula-{key}-{rendering}"),
            &tools.generator.path,
            &verify,
        )?;
        require_success(&record)?;
    }
    let relation_value = read_json(&relation)?;
    refuse_forbidden_relation_keys(&relation_value)?;
    let cnf_value = read_json(&cnf_manifest)?;
    #[cfg(not(feature = "cnf-b16"))]
    let xnf_value = read_json(&xnf_manifest)?;
    #[cfg(not(feature = "cnf-b16"))]
    if cnf_value.pointer("/statistics/forbidden") != xnf_value.pointer("/statistics/forbidden") {
        return Err("rendering manifests disagree on forbidden counters".into());
    }
    if !all_numeric_leaves_zero(
        cnf_value
            .pointer("/statistics/forbidden")
            .ok_or("CNF manifest omits forbidden counters")?,
    ) {
        return Err("generator forbidden counter is nonzero".into());
    }
    let semantic_bits = cnf_value
        .pointer("/statistics/semantic_input_bits")
        .and_then(Value::as_u64)
        .ok_or("manifest omits semantic input bit count")? as usize;
    #[cfg(not(feature = "cnf-b16"))]
    if xnf_value
        .pointer("/statistics/semantic_input_bits")
        .and_then(Value::as_u64)
        != Some(semantic_bits as u64)
    {
        return Err("renderings disagree on semantic input width".into());
    }
    Ok(CaseFiles {
        key,
        relation,
        cnf,
        #[cfg(not(feature = "cnf-b16"))]
        xnf,
        cnf_manifest,
        #[cfg(not(feature = "cnf-b16"))]
        xnf_manifest,
        semantic_bits,
    })
}

fn refuse_forbidden_relation_keys(value: &Value) -> Result<(), String> {
    const FORBIDDEN: [&str; 8] = [
        "expected",
        "label",
        "witness",
        "secret",
        "scalar",
        "discrete_log",
        "pair_table",
        "half_table",
    ];
    fn scan(value: &Value) -> Option<String> {
        match value {
            Value::Object(map) => {
                for (key, child) in map {
                    if FORBIDDEN.contains(&key.as_str()) {
                        return Some(key.clone());
                    }
                    if let Some(found) = scan(child) {
                        return Some(found);
                    }
                }
                None
            }
            Value::Array(values) => values.iter().find_map(scan),
            _ => None,
        }
    }
    if let Some(key) = scan(value) {
        return Err(format!("relation contains forbidden key {key:?}"));
    }
    Ok(())
}

fn all_numeric_leaves_zero(value: &Value) -> bool {
    match value {
        Value::Number(number) => number.as_u64() == Some(0),
        Value::Object(map) => map.values().all(all_numeric_leaves_zero),
        Value::Array(values) => values.iter().all(all_numeric_leaves_zero),
        _ => false,
    }
}

fn solver_status(stdout: &str) -> &'static str {
    if stdout
        .lines()
        .any(|line| matches!(line.trim(), "s SATISFIABLE" | "SAT" | "SATISFIABLE"))
    {
        "sat"
    } else if stdout
        .lines()
        .any(|line| matches!(line.trim(), "s UNSATISFIABLE" | "UNSAT" | "UNSATISFIABLE"))
    {
        "unsat"
    } else {
        "unknown"
    }
}

fn cadical_counter(stdout: &str, name: &str) -> Option<u64> {
    let prefix = format!("{name}:");
    stdout.lines().find_map(|line| {
        line.trim()
            .strip_prefix("c ")?
            .trim_start()
            .strip_prefix(&prefix)?
            .split_whitespace()
            .next()?
            .replace(',', "")
            .parse()
            .ok()
    })
}

fn cadical_resource(stdout: &str, name: &str) -> Option<f64> {
    let prefix = format!("{name}:");
    stdout.lines().find_map(|line| {
        line.trim()
            .strip_prefix("c ")?
            .trim_start()
            .strip_prefix(&prefix)?
            .split_whitespace()
            .next()?
            .parse()
            .ok()
    })
}

fn memory_refusal(record: &CommandRecord) -> bool {
    !record.timed_out
        && (record.signal == Some(libc::SIGSEGV)
            || record.signal == Some(libc::SIGKILL)
            || record
                .sampled_peak_rss_bytes
                .is_some_and(|bytes| bytes >= LIMIT_BYTES * 95 / 100))
}

fn relative(path: &Path, base: &Path) -> String {
    path.strip_prefix(base)
        .unwrap_or(path)
        .display()
        .to_string()
}

fn run_arm(
    output: &Path,
    tools: &Tools,
    case: &CaseFiles,
    backend: &str,
) -> Result<ArmOutcome, String> {
    let name = format!("solve-{}-{backend}", case.key);
    let (program, arguments, proof_path) = match backend {
        "cadical-cnf" => {
            let proof = output.join(case.key).join("cadical.proof.drat");
            (
                &tools.cadical.path,
                vec![
                    "--no-binary".into(),
                    command_path(&case.cnf),
                    command_path(&proof),
                ],
                Some(proof),
            )
        }
        #[cfg(not(feature = "cnf-b16"))]
        "cms-xnf" => (
            &tools.wrapper.path,
            vec![
                "--solver".into(),
                "cms".into(),
                "--file".into(),
                command_path(&case.xnf),
                "--budget".into(),
                CMS_CONFLICT_LIMIT.into(),
                "--model-vars".into(),
                case.semantic_bits.to_string(),
            ],
            None,
        ),
        "cms-cnf" => (
            &tools.wrapper.path,
            vec![
                "--solver".into(),
                "cms".into(),
                "--file".into(),
                command_path(&case.cnf),
                "--budget".into(),
                CMS_CONFLICT_LIMIT.into(),
                "--model-vars".into(),
                case.semantic_bits.to_string(),
            ],
            None,
        ),
        _ => return Err(format!("unknown backend {backend}")),
    };
    let (record, record_path) = run_recorded(output, &name, program, &arguments)?;
    let stdout_path = output.join(&record.stdout.path);
    let stdout = fs::read_to_string(&stdout_path)
        .map_err(|error| format!("read {}: {error}", stdout_path.display()))?;
    let mut forbidden_counters_zero = backend == "cadical-cnf";
    let mut conflicts = None;
    let mut decisions = None;
    let mut propagations = None;
    let mut restarts = None;
    let learned_clauses = None;
    let mut solver_reported_wall_ms = None;
    let mut solver_reported_peak_rss_bytes = None;
    let status = if backend == "cadical-cnf" {
        conflicts = cadical_counter(&stdout, "conflicts");
        decisions = cadical_counter(&stdout, "decisions");
        propagations = cadical_counter(&stdout, "propagations");
        restarts = cadical_counter(&stdout, "restarts");
        solver_reported_wall_ms = cadical_resource(&stdout, "total real time since initialization")
            .map(|value| value * 1e3);
        solver_reported_peak_rss_bytes =
            cadical_resource(&stdout, "maximum resident set size of process")
                .map(|value| (value * 1_000_000.0) as u64);
        let parsed = solver_status(&stdout);
        let exit_agrees = matches!(
            (parsed, record.exit_code),
            ("sat", Some(10)) | ("unsat", Some(20))
        );
        if !record.timed_out && parsed != "unknown" && !exit_agrees {
            return Err(format!("CaDiCaL status/exit disagreement for {name}"));
        }
        parsed.to_owned()
    } else if record.timed_out || record.exit_code != Some(0) {
        "unknown".into()
    } else {
        let value = serde_json::from_str::<Value>(stdout.trim())
            .map_err(|error| format!("parse {name} JSON: {error}"))?;
        forbidden_counters_zero = value.get("forbidden").is_some_and(all_numeric_leaves_zero);
        if !forbidden_counters_zero {
            return Err(format!("{name} reports nonzero forbidden counters"));
        }
        conflicts = value.get("conflicts").and_then(Value::as_u64);
        decisions = value.get("decisions").and_then(Value::as_u64);
        propagations = value.get("propagations").and_then(Value::as_u64);
        solver_reported_wall_ms = value.get("wall_ms").and_then(Value::as_f64);
        solver_reported_peak_rss_bytes = value.get("peak_rss_bytes").and_then(Value::as_u64);
        value
            .get("status")
            .and_then(Value::as_str)
            .unwrap_or("unknown")
            .to_owned()
    };

    let mut outcome = ArmOutcome {
        case: case.key.into(),
        backend: backend.into(),
        status: status.clone(),
        command_record: relative(&record_path, output),
        model_verified: false,
        model_verification_record: None,
        proof_checked: false,
        proof_check_timed_out: false,
        proof_sha256: None,
        proof_checker_record: None,
        forbidden_counters_zero,
        timed_out: record.timed_out,
        memory_refusal: memory_refusal(&record),
        conflicts,
        decisions,
        propagations,
        restarts,
        learned_clauses,
        solver_reported_wall_ms,
        solver_reported_peak_rss_bytes,
    };

    if status == "sat" {
        let verify_command = if backend == "cadical-cnf" {
            "verify-model"
        } else {
            "verify-prefix"
        };
        let arguments = vec![
            verify_command.into(),
            command_path(&case.relation),
            command_path(&stdout_path),
        ];
        let (verify, verify_path) = run_recorded(
            output,
            &format!("verify-model-{}-{backend}", case.key),
            &tools.generator.path,
            &arguments,
        )?;
        outcome.model_verified = !verify.timed_out && verify.exit_code == Some(0);
        outcome.model_verification_record = Some(relative(&verify_path, output));
        if !outcome.model_verified {
            #[cfg(feature = "cnf-b16")]
            if verify.timed_out || memory_refusal(&verify) {
                outcome.status = "unknown-model-check-resource-stop".into();
                outcome.timed_out |= verify.timed_out;
                outcome.memory_refusal |= memory_refusal(&verify);
            } else {
                return Err(format!("SAT model verification failed for {name}"));
            }
            #[cfg(not(feature = "cnf-b16"))]
            return Err(format!("SAT model verification failed for {name}"));
        }
    }

    if status == "unsat" && backend == "cadical-cnf" {
        let proof = proof_path.ok_or("CaDiCaL proof path missing")?;
        let metadata = fs::metadata(&proof)
            .map_err(|error| format!("stat proof {}: {error}", proof.display()))?;
        if metadata.len() == 0 || metadata.len() > LIMIT_BYTES {
            return Err(format!("invalid proof size {}", metadata.len()));
        }
        outcome.proof_sha256 = Some(digest(
            &fs::read(&proof).map_err(|error| format!("read proof: {error}"))?,
        ));
        let arguments = vec![command_path(&case.cnf), command_path(&proof)];
        let (checker, checker_path) = run_recorded(
            output,
            &format!("check-proof-{}-{backend}", case.key),
            &tools.drat_trim.path,
            &arguments,
        )?;
        let checker_stdout = fs::read_to_string(output.join(&checker.stdout.path))
            .map_err(|error| error.to_string())?;
        outcome.proof_checked = !checker.timed_out
            && checker.exit_code == Some(0)
            && checker_stdout.contains("s VERIFIED");
        outcome.proof_check_timed_out = checker.timed_out;
        outcome.proof_checker_record = Some(relative(&checker_path, output));
        if !outcome.proof_checked {
            #[cfg(feature = "cnf-b16")]
            if checker.timed_out || memory_refusal(&checker) {
                outcome.status = "unknown-proof-check-resource-stop".into();
                outcome.timed_out |= checker.timed_out;
                outcome.memory_refusal |= memory_refusal(&checker);
            } else {
                return Err(format!("DRAT check failed for {name}"));
            }
            #[cfg(not(feature = "cnf-b16"))]
            return Err(format!("DRAT check failed for {name}"));
        }
    }
    Ok(outcome)
}

fn grade_case(output: &Path, tools: &Tools, case: &CaseFiles) -> Result<Value, String> {
    let grade = output.join(case.key).join("truth-grade.json");
    let arguments = vec![command_path(&case.relation), command_path(&grade)];
    let (record, _) = run_recorded(
        output,
        &format!("grade-{}", case.key),
        &tools.grader.path,
        &arguments,
    )?;
    require_success(&record)?;
    read_json(&grade)
}

fn validate_prerequisite(cell: Cell, path: Option<&Path>) -> Result<(), String> {
    match (cell.prerequisite, path) {
        (None, None) => Ok(()),
        (None, Some(_)) => Err("G0 does not accept a prerequisite summary".into()),
        (Some(_), None) => Err(format!("{} requires a prior summary", cell.gate)),
        (Some(required), Some(path)) => {
            let value = read_json(path)?;
            if value.get("gate").and_then(Value::as_str) != Some(required)
                || value.get("admitted_to_next_gate").and_then(Value::as_bool) != Some(true)
            {
                return Err(format!("prior summary does not admit {}", cell.gate));
            }
            Ok(())
        }
    }
}

fn artifact_inventory(root: &Path) -> Result<Vec<FileIdentity>, String> {
    fn visit(directory: &Path, result: &mut Vec<PathBuf>) -> Result<(), String> {
        for entry in fs::read_dir(directory).map_err(|error| error.to_string())? {
            let path = entry.map_err(|error| error.to_string())?.path();
            if path.is_dir() {
                visit(&path, result)?;
            } else if path.file_name().and_then(|name| name.to_str())
                != Some("post_call_manifest.json")
            {
                result.push(path);
            }
        }
        Ok(())
    }
    let mut paths = Vec::new();
    visit(root, &mut paths)?;
    paths.sort();
    paths.iter().map(|path| file_identity(path, root)).collect()
}

fn main() -> Result<(), String> {
    let arguments = env::args().skip(1).collect::<Vec<_>>();
    #[cfg(feature = "cnf-b16")]
    let runner_started_unix_ms = unix_ms()?;
    #[cfg(not(feature = "cnf-b16"))]
    if !(arguments.len() == 5 || arguments.len() == 6) {
        return Err([
            "usage: e40-m5-sat-runner <G0|G1|G2|G3> <repository> <new-output-dir>",
            "       <toolchain-receipt.json> <runner-receipt.json> [prior-summary.json]",
        ]
        .join("\n"));
    }
    #[cfg(feature = "cnf-b16")]
    if arguments.len() != 5 {
        return Err([
            "usage: e40-m5-cnf-b16-runner B16 <repository> <new-output-dir>",
            "       <toolchain-receipt.json> <runner-receipt.json>",
        ]
        .join("\n"));
    }
    let cell = CELLS
        .iter()
        .copied()
        .find(|cell| cell.gate == arguments[0])
        .ok_or_else(|| format!("unknown gate {:?}", arguments[0]))?;
    let repository = fs::canonicalize(&arguments[1])
        .map_err(|error| format!("canonicalize repository: {error}"))?;
    let output = PathBuf::from(&arguments[2]);
    let toolchain_receipt = fs::canonicalize(&arguments[3])
        .map_err(|error| format!("canonicalize toolchain receipt: {error}"))?;
    let runner_receipt = fs::canonicalize(&arguments[4])
        .map_err(|error| format!("canonicalize runner receipt: {error}"))?;
    validate_prerequisite(cell, arguments.get(5).map(Path::new))?;
    let tools = load_tools(&repository, &toolchain_receipt, &runner_receipt)?;

    fs::create_dir(&output)
        .map_err(|error| format!("create fresh output {}: {error}", output.display()))?;
    fs::create_dir(output.join("commands")).map_err(|error| error.to_string())?;
    let case_a = generate_case(&output, &tools, cell, "case-a", cell.target_a)?;
    let case_b = generate_case(&output, &tools, cell, "case-b", cell.target_b)?;
    #[cfg(not(feature = "cnf-b16"))]
    let pre_call = json!({
        "schema": "e40.m5-selector-pre-call/v1",
        "gate": cell.gate,
        "p": cell.p,
        "dickson_degree": cell.degree,
        "cases": [
            {
                "key": case_a.key,
                "relation": file_identity(&case_a.relation, &output)?,
                "cnf": file_identity(&case_a.cnf, &output)?,
                "xnf": file_identity(&case_a.xnf, &output)?,
                "cnf_manifest": file_identity(&case_a.cnf_manifest, &output)?,
                "xnf_manifest": file_identity(&case_a.xnf_manifest, &output)?
            },
            {
                "key": case_b.key,
                "relation": file_identity(&case_b.relation, &output)?,
                "cnf": file_identity(&case_b.cnf, &output)?,
                "xnf": file_identity(&case_b.xnf, &output)?,
                "cnf_manifest": file_identity(&case_b.cnf_manifest, &output)?,
                "xnf_manifest": file_identity(&case_b.xnf_manifest, &output)?
            }
        ],
        "candidate_received_expected_labels": false,
        "candidate_received_witnesses": false,
        "candidate_received_secret_scalars": false,
        "candidate_received_pair_or_half_tables": false,
        "solver_calls_before_manifest": 0,
        "limits": {
            "wall_seconds": LIMIT_SECONDS,
            "address_space_bytes": LIMIT_BYTES,
            "formula_proof_bytes": LIMIT_BYTES,
            "threads": 1
        },
        "checkpoint_s3_admitted": false,
        "checkpoint_s3_skip_reason": "user requested Git-only custody",
        "pcc": "unverified"
    });
    #[cfg(feature = "cnf-b16")]
    let pre_call = json!({
        "schema": "e40.m5-cnf-b16-pre-call/v1",
        "gate": cell.gate,
        "p": cell.p,
        "dickson_degree": cell.degree,
        "renderings": ["ordinary-cnf"],
        "solver_order": SOLVER_SEQUENCE,
        "runner_invocation": {
            "program": env::current_exe()
                .map_err(|error| format!("resolve current executable: {error}"))?
                .display()
                .to_string(),
            "arguments": &arguments,
            "current_directory": env::current_dir()
                .map_err(|error| format!("resolve current directory: {error}"))?
                .display()
                .to_string(),
            "started_unix_ms": runner_started_unix_ms
        },
        "receipts": {
            "toolchain": file_identity(&toolchain_receipt, &repository)?,
            "runner": file_identity(&runner_receipt, &repository)?
        },
        "executables": {
            "runner": file_identity(
                &env::current_exe().map_err(|error| format!("resolve current executable: {error}"))?,
                &repository
            )?,
            "generator": file_identity(&tools.generator.path, &repository)?,
            "grader": file_identity(&tools.grader.path, &repository)?,
            "external_wrapper": file_identity(&tools.wrapper.path, &repository)?,
            "cadical": file_identity(&tools.cadical.path, &repository)?,
            "drat_trim": file_identity(&tools.drat_trim.path, &repository)?
        },
        "cases": [
            {
                "key": case_a.key,
                "relation": file_identity(&case_a.relation, &output)?,
                "cnf": file_identity(&case_a.cnf, &output)?,
                "cnf_manifest": file_identity(&case_a.cnf_manifest, &output)?
            },
            {
                "key": case_b.key,
                "relation": file_identity(&case_b.relation, &output)?,
                "cnf": file_identity(&case_b.cnf, &output)?,
                "cnf_manifest": file_identity(&case_b.cnf_manifest, &output)?
            }
        ],
        "candidate_received_expected_labels": false,
        "candidate_received_witnesses": false,
        "candidate_received_secret_scalars": false,
        "candidate_received_pair_or_half_tables": false,
        "candidate_enumerated_complete_selector_assignments": false,
        "solver_calls_before_manifest": 0,
        "limits": {
            "wall_seconds": LIMIT_SECONDS,
            "address_space_bytes": LIMIT_BYTES,
            "formula_proof_bytes": LIMIT_BYTES,
            "threads": 1
        },
        "checkpoint_s3_admitted": false,
        "checkpoint_s3_skip_reason": "user requested Git-only custody",
        "pcc": "unverified"
    });
    write_json_new(&output.join("pre_call_manifest.json"), &pre_call)?;

    let mut outcomes = Vec::new();
    #[cfg(not(feature = "cnf-b16"))]
    let mut consecutive_timeouts = 0;
    #[cfg(not(feature = "cnf-b16"))]
    let mut stopped = false;
    for (case_key, backend) in SOLVER_SEQUENCE {
        #[cfg(not(feature = "cnf-b16"))]
        if stopped {
            outcomes.push(ArmOutcome {
                case: case_key.into(),
                backend: backend.into(),
                status: "skipped-after-stop-rule".into(),
                command_record: String::new(),
                model_verified: false,
                model_verification_record: None,
                proof_checked: false,
                proof_check_timed_out: false,
                proof_sha256: None,
                proof_checker_record: None,
                forbidden_counters_zero: true,
                timed_out: false,
                memory_refusal: false,
                conflicts: None,
                decisions: None,
                propagations: None,
                restarts: None,
                learned_clauses: None,
                solver_reported_wall_ms: None,
                solver_reported_peak_rss_bytes: None,
            });
            continue;
        }
        let case = if case_key == "case-a" {
            &case_a
        } else {
            &case_b
        };
        let outcome = run_arm(&output, &tools, case, backend)?;
        #[cfg(not(feature = "cnf-b16"))]
        if outcome.timed_out {
            consecutive_timeouts += 1;
        } else {
            consecutive_timeouts = 0;
        }
        #[cfg(not(feature = "cnf-b16"))]
        if consecutive_timeouts >= 2 || outcome.memory_refusal {
            stopped = true;
        }
        outcomes.push(outcome);
    }

    // Truth labels and any grader witness are created only after every
    // candidate solver process has exited or the frozen stop rule has fired.
    let grade_a = grade_case(&output, &tools, &case_a)?;
    let grade_b = grade_case(&output, &tools, &case_b)?;
    let truth_a = grade_a.get("positive").and_then(Value::as_bool);
    let truth_b = grade_b.get("positive").and_then(Value::as_bool);
    if truth_a != Some(true) || truth_b != Some(false) {
        return Err("isolated grader disagrees with frozen control roles".into());
    }
    let cadical_negative_proved = outcomes.iter().any(|outcome| {
        outcome.case == "case-b"
            && outcome.backend == "cadical-cnf"
            && outcome.status == "unsat"
            && outcome.proof_checked
    });
    let admitted = outcomes.iter().all(|outcome| match outcome.case.as_str() {
        "case-a" => outcome.status == "sat" && outcome.model_verified,
        "case-b" => {
            outcome.status == "unsat"
                && (outcome.backend == "cadical-cnf" || cadical_negative_proved)
        }
        _ => false,
    });
    #[cfg(not(feature = "cnf-b16"))]
    let summary = json!({
        "schema": "e40.m5-selector-cell-summary/v1",
        "gate": cell.gate,
        "p": cell.p,
        "dickson_degree": cell.degree,
        "outcomes": outcomes,
        "post_solver_truth": {
            "case-a": grade_a,
            "case-b": grade_b
        },
        "admitted_to_next_gate": admitted,
        "decision": if admitted { "complete" } else { "encoding-rejected-or-censored" },
        "checkpoint_s3_admitted": false,
        "checkpoint_s3_skip_reason": "user requested Git-only custody",
        "pcc": "unverified"
    });
    #[cfg(feature = "cnf-b16")]
    let summary = json!({
        "schema": "e40.m5-cnf-b16-summary/v1",
        "gate": cell.gate,
        "p": cell.p,
        "dickson_degree": cell.degree,
        "semantic_assignment_count": 4032,
        "semantic_growth_from_g0": 126,
        "outcomes": outcomes,
        "post_solver_truth": {
            "case-a": grade_a,
            "case-b": grade_b
        },
        "finite_b16_completion": admitted,
        "decision": if admitted { "finite-b16-completion" } else { "ordinary-cnf-selector-rejected-at-b16" },
        "checkpoint_s3_admitted": false,
        "checkpoint_s3_skip_reason": "user requested Git-only custody",
        "pcc": "unverified"
    });
    write_json_new(&output.join("summary.json"), &summary)?;
    let post = json!({
        "schema": if cfg!(feature = "cnf-b16") {
            "e40.m5-cnf-b16-post-call/v1"
        } else {
            "e40.m5-selector-post-call-manifest/v1"
        },
        "gate": cell.gate,
        "artifacts": artifact_inventory(&output)?,
        "pcc": "unverified"
    });
    write_json_new(&output.join("post_call_manifest.json"), &post)?;
    println!(
        "{}",
        serde_json::to_string_pretty(&summary).map_err(|error| error.to_string())?
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(not(feature = "cnf-b16"))]
    #[test]
    fn frozen_cells_chain_in_order() {
        assert_eq!(CELLS[0].prerequisite, None);
        assert_eq!(CELLS[1].prerequisite, Some("G0"));
        assert_eq!(CELLS[2].prerequisite, Some("G1"));
        assert_eq!(CELLS[3].prerequisite, Some("G2"));
    }

    #[cfg(feature = "cnf-b16")]
    #[test]
    fn frozen_cnf_b16_cell_and_order() {
        assert_eq!(CELLS.len(), 1);
        assert_eq!(CELLS[0].gate, "B16");
        assert_eq!(CELLS[0].p, 8191);
        assert_eq!(CELLS[0].degree, 16);
        assert_eq!(CELLS[0].target_a, (1283, 3333));
        assert_eq!(CELLS[0].target_b, (1, 1857));
        assert_eq!(CELLS[0].prerequisite, None);
        assert_eq!(
            SOLVER_SEQUENCE,
            [
                ("case-a", "cadical-cnf"),
                ("case-b", "cms-cnf"),
                ("case-a", "cms-cnf"),
                ("case-b", "cadical-cnf"),
            ]
        );
        assert!(SOLVER_SEQUENCE
            .iter()
            .all(|(_, backend)| backend.ends_with("-cnf")));
        assert!(validate_prerequisite(CELLS[0], None).is_ok());
        assert!(validate_prerequisite(CELLS[0], Some(Path::new("unexpected"))).is_err());
    }

    #[test]
    fn status_parser_is_exact() {
        assert_eq!(solver_status("c hello\ns SATISFIABLE\nv 1 0\n"), "sat");
        assert_eq!(solver_status("s UNSATISFIABLE\n"), "unsat");
        assert_eq!(solver_status("c SATISFIABLE is not a verdict\n"), "unknown");
    }

    #[test]
    fn forbidden_key_and_counter_guards_fail_closed() {
        assert!(refuse_forbidden_relation_keys(&json!({"curve": {}, "points": []})).is_ok());
        assert!(refuse_forbidden_relation_keys(&json!({"witness": [1, 2]})).is_err());
        assert!(all_numeric_leaves_zero(&json!({"a": 0, "b": {"c": 0}})));
        assert!(!all_numeric_leaves_zero(&json!({"a": 1})));
        assert!(!all_numeric_leaves_zero(&json!({"a": null})));
    }
}

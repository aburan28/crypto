use crate::shared::{
    atomic_json, native_source_sha256, parse_case, producer_source_sha256, read_object, sha256,
    study_dir, suffix, AS_LIMIT, CONTROLS, FIXTURES, VERIFIER_FULL_LIMIT, VERIFIER_PARTIAL_LIMIT,
};
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::ffi::CStr;
use std::fs::{self, File, OpenOptions};
use std::io::Write;
use std::os::unix::fs::PermissionsExt;
use std::os::unix::process::CommandExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::thread;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

fn utc_now() -> String {
    let elapsed = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock before epoch");
    let seconds = elapsed.as_secs() as libc::time_t;
    let mut result: libc::tm = unsafe { std::mem::zeroed() };
    unsafe { libc::gmtime_r(&seconds, &mut result) };
    format!(
        "{:04}-{:02}-{:02}T{:02}:{:02}:{:02}.{:09}+00:00",
        result.tm_year + 1900,
        result.tm_mon + 1,
        result.tm_mday,
        result.tm_hour,
        result.tm_min,
        result.tm_sec,
        elapsed.subsec_nanos()
    )
}

fn host_info() -> Value {
    let mut uname: libc::utsname = unsafe { std::mem::zeroed() };
    let platform = if unsafe { libc::uname(&mut uname) } == 0 {
        let field = |value: &[libc::c_char]| {
            unsafe { CStr::from_ptr(value.as_ptr()) }
                .to_string_lossy()
                .into_owned()
        };
        format!(
            "{}-{}-{}",
            field(&uname.sysname),
            field(&uname.release),
            field(&uname.machine)
        )
    } else {
        "unknown".to_owned()
    };
    let cpu_model = fs::read_to_string("/proc/cpuinfo").ok().and_then(|source| {
        source.lines().find_map(|line| {
            line.strip_prefix("model name").and_then(|rest| {
                rest.split_once(':')
                    .map(|(_, model)| model.trim().to_owned())
            })
        })
    });
    let rustc = Command::new("rustc")
        .arg("--version")
        .output()
        .ok()
        .filter(|output| output.status.success())
        .map(|output| String::from_utf8_lossy(&output.stdout).trim().to_owned());
    json!({
        "platform": platform,
        "cpu_model": cpu_model,
        "logical_cpus": thread::available_parallelism().ok().map(|n| n.get()),
        "rustc": rustc,
        "producer_threads": 1,
        "thread_env": {"RAYON_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
        "runner_language": "rust",
    })
}

fn run_git(repo: &Path, args: &[&str]) -> Result<String, String> {
    let output = Command::new("git")
        .args(args)
        .current_dir(repo)
        .output()
        .map_err(|e| format!("git {}: {e}", args.join(" ")))?;
    if !output.status.success() {
        return Err(format!(
            "git {}: {}",
            args.join(" "),
            String::from_utf8_lossy(&output.stderr).trim()
        ));
    }
    Ok(String::from_utf8_lossy(&output.stdout).trim().to_owned())
}

fn frozen_source(here: &Path) -> Result<String, String> {
    let repo = here
        .parent()
        .and_then(Path::parent)
        .ok_or("study outside repository")?;
    let paths = [
        "research/m61_dickson_y_matrix_20261204/PROTOCOL.md",
        "research/m61_dickson_y_matrix_20261204/native_panel",
        "research/m61_dickson_y_matrix_20261204/producer",
        "research/m61_dickson_y_matrix_20261204/verifier",
    ];
    let mut args = vec!["status", "--porcelain", "--"];
    args.extend(paths);
    let dirty = run_git(repo, &args)?;
    if !dirty.is_empty() {
        return Err(format!("scientific source is not committed: {dirty}"));
    }
    for path in paths {
        if run_git(repo, &["ls-files", "--", path])?.is_empty() {
            return Err(format!("scientific source is untracked: {path}"));
        }
    }
    run_git(repo, &["rev-parse", "HEAD"])
}

fn time_ns(value: libc::timeval) -> u64 {
    (value.tv_sec as u64)
        .saturating_mul(1_000_000_000)
        .saturating_add((value.tv_usec as u64).saturating_mul(1_000))
}

fn status_code(status: libc::c_int) -> Option<i32> {
    if libc::WIFEXITED(status) {
        Some(libc::WEXITSTATUS(status))
    } else if libc::WIFSIGNALED(status) {
        Some(-libc::WTERMSIG(status))
    } else {
        None
    }
}

/// Native wait4 receipt. The child enters its own session so timeout kills descendants.
fn external_call(
    command: &[String],
    prefix: &Path,
    deadline: u64,
    cap: bool,
) -> Result<Value, String> {
    if command.is_empty() {
        return Err("empty external command".to_owned());
    }
    let stdout_path = suffix(prefix, "stdout");
    let stderr_path = suffix(prefix, "stderr");
    let stdout = File::create(&stdout_path).map_err(|e| e.to_string())?;
    let stderr = File::create(&stderr_path).map_err(|e| e.to_string())?;
    let start = Instant::now();
    let mut timed_out = false;
    let mut error: Option<String> = None;
    let mut returncode: Option<i32> = None;
    let mut usage: Option<libc::rusage> = None;
    let mut process = Command::new(&command[0]);
    process
        .args(&command[1..])
        .stdout(Stdio::from(stdout))
        .stderr(Stdio::from(stderr))
        .env("RAYON_NUM_THREADS", "1")
        .env("OMP_NUM_THREADS", "1");
    unsafe {
        process.pre_exec(move || {
            if libc::setsid() == -1 {
                return Err(std::io::Error::last_os_error());
            }
            if cap {
                let limit = libc::rlimit {
                    rlim_cur: AS_LIMIT,
                    rlim_max: AS_LIMIT,
                };
                if libc::setrlimit(libc::RLIMIT_AS, &limit) == -1 {
                    return Err(std::io::Error::last_os_error());
                }
            }
            Ok(())
        });
    }
    match process.spawn() {
        Ok(child) => {
            let pid = child.id() as libc::pid_t;
            loop {
                let mut raw_status: libc::c_int = 0;
                let mut raw_usage: libc::rusage = unsafe { std::mem::zeroed() };
                let result =
                    unsafe { libc::wait4(pid, &mut raw_status, libc::WNOHANG, &mut raw_usage) };
                if result == pid {
                    returncode = status_code(raw_status);
                    usage = Some(raw_usage);
                    break;
                }
                if result == -1 {
                    error = Some(format!("wait4: {}", std::io::Error::last_os_error()));
                    unsafe {
                        libc::kill(-pid, libc::SIGKILL);
                    }
                    break;
                }
                if start.elapsed() >= Duration::from_secs(deadline) {
                    timed_out = true;
                    unsafe {
                        libc::kill(-pid, libc::SIGKILL);
                    }
                    let result = unsafe { libc::wait4(pid, &mut raw_status, 0, &mut raw_usage) };
                    if result == pid {
                        returncode = status_code(raw_status);
                        usage = Some(raw_usage);
                    } else {
                        error = Some(format!(
                            "wait4 after timeout: {}",
                            std::io::Error::last_os_error()
                        ));
                    }
                    break;
                }
                thread::sleep(Duration::from_millis(20));
            }
        }
        Err(e) => {
            error = Some(format!("spawn: {e}"));
            fs::write(&stderr_path, error.as_deref().unwrap_or("spawn error"))
                .map_err(|e| format!("write spawn error: {e}"))?;
        }
    }
    let receipt = json!({
        "schema": "m61-dickson-y-external-call/v1",
        "command": command,
        "deadline_seconds": deadline,
        "rlimit_as_bytes": cap.then_some(AS_LIMIT),
        "thread_env": {"RAYON_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
        "wall_ns": start.elapsed().as_nanos().min(u64::MAX as u128) as u64,
        "timed_out": timed_out,
        "returncode": returncode,
        "error": error,
        "user_cpu_ns": usage.as_ref().map(|usage| time_ns(usage.ru_utime)),
        "system_cpu_ns": usage.as_ref().map(|usage| time_ns(usage.ru_stime)),
        "peak_rss_kib": usage.as_ref().map(|usage| usage.ru_maxrss as u64),
        "stdout_sha256": sha256(&stdout_path)?,
        "stderr_sha256": sha256(&stderr_path)?,
    });
    atomic_json(&suffix(prefix, "call.json"), &receipt)?;
    Ok(receipt)
}

fn synthetic_censor(
    output: &Path,
    fixture: crate::shared::Fixture,
    reason: &str,
) -> Result<(PathBuf, Value), String> {
    let directory = output.join("external_censors");
    fs::create_dir_all(&directory).map_err(|e| e.to_string())?;
    let path = directory.join(format!("{}.tsv", fixture.id));
    fs::write(
        &path,
        format!(
            "case\t{}\t{}\t{}\t{}\t{}\tundetermined\t0\t0\n",
            fixture.id, fixture.p, fixture.b, fixture.x, fixture.y
        ),
    )
    .map_err(|e| e.to_string())?;
    Ok((path, json!({"reason": reason, "kind": "external_censor"})))
}

fn run_control(
    producer: &Path,
    name: &str,
    output: &Path,
    source_hash: &str,
) -> Result<Value, String> {
    let prefix = output.join("controls").join(name);
    let command = vec![
        producer.display().to_string(),
        "--control".into(),
        name.into(),
        prefix.display().to_string(),
    ];
    let call = external_call(&command, &prefix, 120, true)?;
    let json_path = suffix(&prefix, "json");
    let tsv_path = suffix(&prefix, "tsv");
    let record = read_object(&json_path);
    let passed = call["returncode"] == 0
        && call["timed_out"] == false
        && record.as_ref().is_some_and(|record| {
            record["control_id"] == name
                && record["passed"] == true
                && record["source_sha256"] == source_hash
        })
        && tsv_path.is_file();
    Ok(json!({
        "name": name, "passed": passed, "call": call,
        "producer_json_sha256": if record.is_some() { Some(sha256(&json_path)?) } else { None },
        "producer_tsv_sha256": if tsv_path.is_file() { Some(sha256(&tsv_path)?) } else { None },
    }))
}

fn run_case(
    producer: &Path,
    fixture: crate::shared::Fixture,
    output: &Path,
    construction_only: bool,
    source_hash: &str,
) -> Result<Value, String> {
    let prefix = output.join(fixture.id);
    let mut command = vec![
        producer.display().to_string(),
        "--fixture".into(),
        fixture.id.into(),
        fixture.p.to_string(),
        fixture.b.to_string(),
        fixture.x.to_string(),
        fixture.y.to_string(),
        fixture.deadline.to_string(),
        "32".into(),
        prefix.display().to_string(),
    ];
    if construction_only {
        command.push("--construction-only".into());
    }
    let call = external_call(&command, &prefix, fixture.deadline, true)?;
    let tsv = suffix(&prefix, "tsv");
    let cost = suffix(&prefix, "json");
    let row = parse_case(&tsv, fixture.id);
    let record = read_object(&cost);
    let reason = if call["timed_out"] == true {
        Some("external_wall_timeout")
    } else if call["returncode"] != 0 {
        Some("producer_process_failure")
    } else if row.is_none() {
        Some("producer_tsv_missing_or_malformed")
    } else if record.is_none() {
        Some("producer_json_missing_or_malformed")
    } else {
        let row = row.as_ref().expect("checked");
        let record = record.as_ref().expect("checked");
        if record["fixture_id"] != fixture.id
            || record["p"] != fixture.p
            || record["b"] != fixture.b
            || record["target"] != json!({"x": fixture.x, "y": fixture.y})
            || record["verdict"] != row["verdict"]
            || record["complete"] != row["complete"]
            || record["candidate_count"] != row["candidate_count"]
            || record["source_sha256"] != source_hash
        {
            Some("producer_json_identity_or_status_mismatch")
        } else if construction_only && row["verdict"] != "construction_only" {
            Some("unverified_b16_search_attempt")
        } else if !construction_only && row["verdict"] == "construction_only" {
            Some("unexpected_construction_only")
        } else {
            None
        }
    };
    let (selected, censor, external_status) = if let Some(reason) = reason {
        let (selected, censor) = synthetic_censor(output, fixture, reason)?;
        (selected, Some(censor), "external_censor")
    } else {
        (tsv.clone(), None, "completed_process")
    };
    Ok(json!({
        "fixture_id": fixture.id,
        "mode": if construction_only { "construction_only" } else { "search_or_geometry" },
        "external_status": external_status,
        "call": call,
        "producer_tsv_path": tsv.is_file().then(|| tsv.display().to_string()),
        "producer_tsv_sha256": if tsv.is_file() { Some(sha256(&tsv)?) } else { None },
        "producer_json_path": cost.is_file().then(|| cost.display().to_string()),
        "producer_json_sha256": if cost.is_file() { Some(sha256(&cost)?) } else { None },
        "selected_tsv_path": selected.display().to_string(),
        "selected_tsv_sha256": sha256(&selected)?,
        "selected_case": parse_case(&selected, fixture.id),
        "censor": censor,
    }))
}

#[derive(Clone, Copy)]
enum VerifyMode {
    Full,
    Partial,
    FixedControls,
    ControlFiles,
}

fn run_verifier(
    verifier: &Path,
    expected_hash: &str,
    label: &str,
    output: &Path,
    files: &[PathBuf],
    mode: VerifyMode,
) -> Result<Value, String> {
    if sha256(verifier)? != expected_hash {
        return Err(format!(
            "{}: copied qualifier changed before {label}",
            verifier.display()
        ));
    }
    let mut command = vec![verifier.display().to_string()];
    match mode {
        VerifyMode::Full => {}
        VerifyMode::Partial => command.push("--partial".into()),
        VerifyMode::FixedControls => command.push("--controls".into()),
        VerifyMode::ControlFiles => command.push("--control-file".into()),
    }
    command.extend(files.iter().map(|path| path.display().to_string()));
    let prefix = output.join("checks").join(label);
    let deadline = if matches!(mode, VerifyMode::Full) {
        VERIFIER_FULL_LIMIT
    } else {
        VERIFIER_PARTIAL_LIMIT
    };
    let call = external_call(&command, &prefix, deadline, false)?;
    if sha256(verifier)? != expected_hash {
        return Err(format!(
            "{}: copied qualifier changed after {label}",
            verifier.display()
        ));
    }
    let passed = call["returncode"] == 0 && call["timed_out"] == false;
    Ok(json!({
        "name": label, "passed": passed, "call": call,
        "case_paths": files.iter().map(|path| path.display().to_string()).collect::<Vec<_>>(),
    }))
}

fn selected_path(item: &Value) -> Result<PathBuf, String> {
    item["selected_tsv_path"]
        .as_str()
        .map(PathBuf::from)
        .ok_or_else(|| "selected_tsv_path missing".to_owned())
}

fn gate_for_prime(
    prime: u64,
    by_id: &BTreeMap<String, Value>,
    verification: &Value,
) -> Result<Value, String> {
    let pos = by_id
        .get(&format!("p{prime}_b8_pos"))
        .ok_or("B8 pos missing")?;
    let miss = by_id
        .get(&format!("p{prime}_b8_miss"))
        .ok_or("B8 miss missing")?;
    let complete = pos["external_status"] == "completed_process"
        && miss["external_status"] == "completed_process"
        && pos["selected_case"]["verdict"] == "solutions"
        && pos["selected_case"]["complete"] == true
        && miss["selected_case"]["verdict"] == "miss"
        && miss["selected_case"]["complete"] == true;
    let verified = verification["passed"] == true;
    let allow = complete && verified;
    Ok(json!({
        "prime": prime, "b8_pair_complete": complete,
        "partial_verifier_passed": verified, "allow_b16_search": allow,
        "reason": if allow { "complete_verified_b8_pair" } else { "b8_pair_not_complete_verified" },
    }))
}

fn mutation_attempt(
    verifier: &Path,
    qualifier_hash: &str,
    output: &Path,
    label: &str,
    source: &Path,
    line_index: usize,
    field_index: usize,
    replacement: &str,
    control_file: bool,
) -> Result<Value, String> {
    let text = fs::read_to_string(source).map_err(|e| e.to_string())?;
    let mut lines: Vec<Vec<String>> = text
        .lines()
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect();
    let old = lines
        .get_mut(line_index)
        .and_then(|line| line.get_mut(field_index))
        .ok_or_else(|| format!("{label}: mutation field absent"))?;
    if old == replacement {
        return Err(format!("{label}: no actual mutation"));
    }
    let prior = old.clone();
    *old = replacement.to_owned();
    let directory = output.join("mutations");
    fs::create_dir_all(&directory).map_err(|e| e.to_string())?;
    let path = directory.join(format!("{label}.tsv"));
    let mut bytes = lines
        .iter()
        .map(|row| row.join("\t"))
        .collect::<Vec<_>>()
        .join("\n");
    bytes.push('\n');
    fs::write(&path, bytes).map_err(|e| e.to_string())?;
    let verification = run_verifier(
        verifier,
        qualifier_hash,
        &format!("mutation_{label}"),
        output,
        &[path.clone()],
        if control_file {
            VerifyMode::ControlFiles
        } else {
            VerifyMode::Partial
        },
    )?;
    let call = &verification["call"];
    let rejected = call["returncode"].as_i64().is_some_and(|code| code != 0)
        && call["timed_out"] == false
        && call["error"].is_null();
    Ok(json!({
        "name": label, "source": source.display().to_string(),
        "mutated_path": path.display().to_string(), "old": prior,
        "new": replacement, "line": line_index, "field": field_index,
        "rejected": rejected, "verification": verification,
    }))
}

fn mutation_probe(
    verifier: &Path,
    qualifier_hash: &str,
    by_id: &BTreeMap<String, Value>,
    output: &Path,
) -> Result<Vec<Value>, String> {
    let case_source = selected_path(by_id.get("p367_b4_pos").ok_or("positive case missing")?)?;
    let control_source = output.join("controls/planted.tsv");
    let case = fs::read_to_string(&case_source).map_err(|e| e.to_string())?;
    let fields: Vec<_> = case
        .lines()
        .next()
        .ok_or("positive case empty")?
        .split('\t')
        .collect();
    let target_x: u64 = fields
        .get(4)
        .ok_or("target x missing")?
        .parse()
        .map_err(|e| format!("target x: {e}"))?;
    let flipped = if fields.get(6) == Some(&"miss") {
        "solutions"
    } else {
        "miss"
    };
    let mut result = vec![
        mutation_attempt(
            verifier,
            qualifier_hash,
            output,
            "target_x",
            &case_source,
            0,
            4,
            &((target_x + 1) % 367).to_string(),
            false,
        )?,
        mutation_attempt(
            verifier,
            qualifier_hash,
            output,
            "verdict",
            &case_source,
            0,
            6,
            flipped,
            false,
        )?,
    ];
    let control = fs::read_to_string(&control_source).map_err(|e| e.to_string())?;
    let candidate: Vec<_> = control
        .lines()
        .nth(1)
        .ok_or("planted control lacks candidate")?
        .split('\t')
        .collect();
    for (label, index) in [("guard_discriminant", 12), ("witness_x", 14)] {
        let current: u64 = candidate
            .get(index)
            .ok_or(format!("{label} absent"))?
            .parse()
            .map_err(|e| format!("{label}: {e}"))?;
        result.push(mutation_attempt(
            verifier,
            qualifier_hash,
            output,
            label,
            &control_source,
            1,
            index,
            &((current + 1) % 8191).to_string(),
            true,
        )?);
    }
    Ok(result)
}

fn persist(path: &Path, summary: &Value) -> Result<(), String> {
    atomic_json(path, summary)
}

fn create_immutable_manifest(path: &Path, value: &Value) -> Result<(), String> {
    let mut bytes = serde_json::to_vec_pretty(value).map_err(|e| e.to_string())?;
    bytes.push(b'\n');
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|e| format!("refusing manifest replacement {}: {e}", path.display()))?;
    file.write_all(&bytes)
        .map_err(|e| format!("{}: {e}", path.display()))?;
    file.sync_all()
        .map_err(|e| format!("{}: {e}", path.display()))?;
    fs::set_permissions(path, fs::Permissions::from_mode(0o444))
        .map_err(|e| format!("{}: {e}", path.display()))
}

fn write_post_call(
    path: &Path,
    summary_path: &Path,
    summary: &Value,
    build_hash: &str,
    pre_hash: &str,
    producer: &Path,
    producer_hash: &str,
    verifier_template: &Path,
    template_hash: &str,
    qualifier: &Path,
    qualifier_hash: &str,
) -> Result<(), String> {
    let observed_producer = sha256(producer)?;
    let observed_template = sha256(verifier_template)?;
    let observed_qualifier = sha256(qualifier)?;
    if observed_producer != producer_hash
        || observed_template != template_hash
        || observed_qualifier != qualifier_hash
    {
        return Err("binary changed between build and post-call custody".into());
    }
    create_immutable_manifest(
        path,
        &json!({
            "schema": "m61-dickson-y-post-call-manifest/v1",
            "phase": "post_call", "recorded_utc": utc_now(),
            "source_head": summary["source_head"],
            "status": summary["status"],
            "summary_path": summary_path.display().to_string(),
            "summary_sha256": sha256(summary_path)?,
            "build_manifest_sha256": build_hash,
            "pre_call_manifest_sha256": pre_hash,
            "producer_binary_sha256": observed_producer,
            "verifier_template_binary_sha256": observed_template,
            "qualifier_binary_sha256": observed_qualifier,
        }),
    )
}

fn executable(path: &Path) -> bool {
    path.is_file()
        && std::os::unix::fs::PermissionsExt::mode(&fs::metadata(path).unwrap().permissions())
            & 0o111
            != 0
}

pub fn run_cli(args: &[String]) -> Result<(), String> {
    if args.len() != 3 {
        return Err("run requires PRODUCER VERIFIER OUTPUT".to_owned());
    }
    let here = study_dir();
    let source_head = frozen_source(&here)?;
    let producer = fs::canonicalize(&args[0]).map_err(|e| format!("producer: {e}"))?;
    let verifier = fs::canonicalize(&args[1]).map_err(|e| format!("verifier: {e}"))?;
    for binary in [&producer, &verifier] {
        if !executable(binary) {
            return Err(format!("not executable: {}", binary.display()));
        }
    }
    let requested_output = PathBuf::from(&args[2]);
    if requested_output.exists()
        && (!requested_output.is_dir()
            || fs::read_dir(&requested_output)
                .map_err(|e| e.to_string())?
                .next()
                .is_some())
    {
        return Err("output directory must be new or empty".to_owned());
    }
    fs::create_dir_all(&requested_output).map_err(|e| e.to_string())?;
    let output = fs::canonicalize(&requested_output).map_err(|e| e.to_string())?;
    for directory in ["controls", "checks", "custody", "qualifier"] {
        fs::create_dir(output.join(directory)).map_err(|e| e.to_string())?;
    }
    let summary_path = output.join("panel_summary.json");
    let source_hash = producer_source_sha256(&here)?;
    let native_hash = native_source_sha256(&here)?;
    let protocol_hash = sha256(&here.join("PROTOCOL.md"))?;
    let verifier_source_hash = sha256(&here.join("verifier/verify.rs"))?;
    let producer_binary_hash = sha256(&producer)?;
    let verifier_template_hash = sha256(&verifier)?;
    let build_path = output.join("custody/build_manifest.json");
    let pre_path = output.join("custody/pre_call_manifest.json");
    let post_path = output.join("custody/post_call_manifest.json");
    create_immutable_manifest(
        &build_path,
        &json!({
            "schema": "m61-dickson-y-build-manifest/v1", "phase": "build",
            "recorded_utc": utc_now(), "source_head": source_head,
            "protocol_sha256": protocol_hash,
            "native_panel_source_sha256": native_hash,
            "producer_source_sha256": source_hash,
            "verifier_source_sha256": verifier_source_hash,
            "producer_binary": producer.display().to_string(),
            "producer_binary_sha256": producer_binary_hash,
            "verifier_template_binary": verifier.display().to_string(),
            "verifier_template_binary_sha256": verifier_template_hash,
        }),
    )?;
    let build_hash = sha256(&build_path)?;
    let qualifier = output.join("qualifier/verifier");
    fs::copy(&verifier, &qualifier).map_err(|e| format!("copy qualifier: {e}"))?;
    fs::set_permissions(&qualifier, fs::Permissions::from_mode(0o555))
        .map_err(|e| format!("qualifier permissions: {e}"))?;
    let qualifier_hash = sha256(&qualifier)?;
    if qualifier_hash != verifier_template_hash {
        return Err("copied qualifier hash differs from verifier template".into());
    }
    create_immutable_manifest(
        &pre_path,
        &json!({
            "schema": "m61-dickson-y-pre-call-manifest/v1", "phase": "pre_call",
            "recorded_utc": utc_now(), "source_head": source_head,
            "build_manifest_path": build_path.display().to_string(),
            "build_manifest_sha256": build_hash,
            "qualifier_binary": qualifier.display().to_string(),
            "qualifier_binary_sha256": qualifier_hash,
            "qualifier_mode": "0555",
            "producer_binary_sha256": producer_binary_hash,
            "verifier_template_binary_sha256": verifier_template_hash,
        }),
    )?;
    let pre_hash = sha256(&pre_path)?;
    let mut summary = json!({
        "schema": "m61-dickson-y-panel/v2", "started_utc": utc_now(),
        "complete": false, "source_head": source_head,
        "protocol_sha256": protocol_hash,
        "runner_sha256": native_hash,
        "analyzer_sha256": sha256(&here.join("native_panel/src/analyzer.rs"))?,
        "native_panel_source_sha256": native_hash,
        "runner_language": "rust",
        "native_panel_source_hash_format": "SHA256(src/main.rs || NUL || src/runner.rs || NUL || src/shared.rs || NUL || src/analyzer.rs || NUL || Cargo.toml || NUL || Cargo.lock || NUL)",
        "producer_source_sha256": source_hash,
        "producer_source_hash_format": "SHA256(src/main.rs || NUL || Cargo.toml || NUL || Cargo.lock); only src/main.rs allowed",
        "verifier_source_sha256": verifier_source_hash,
        "producer_binary": producer.display().to_string(),
        "producer_binary_sha256": producer_binary_hash,
        "verifier_template_binary": verifier.display().to_string(),
        "verifier_template_binary_sha256": verifier_template_hash,
        "qualifier_binary": qualifier.display().to_string(),
        "qualifier_binary_sha256": qualifier_hash,
        "verifier_binary": qualifier.display().to_string(),
        "verifier_binary_sha256": qualifier_hash,
        "build_manifest_path": build_path.display().to_string(),
        "build_manifest_sha256": build_hash,
        "pre_call_manifest_path": pre_path.display().to_string(),
        "pre_call_manifest_sha256": pre_hash,
        "post_call_manifest_path": post_path.display().to_string(),
        "host": host_info(),
        "manifest_order": FIXTURES.iter().map(|fixture| fixture.id).collect::<Vec<_>>(),
        "control_order": CONTROLS,
        "controls": [], "cases": [], "verifications": [],
        "gates": {}, "mutations": [],
    });
    persist(&summary_path, &summary)?;
    let independent = run_verifier(
        &qualifier,
        &qualifier_hash,
        "fixed_controls",
        &output,
        &[],
        VerifyMode::FixedControls,
    )?;
    summary["verifications"]
        .as_array_mut()
        .unwrap()
        .push(independent.clone());
    persist(&summary_path, &summary)?;
    for name in CONTROLS {
        let result = run_control(&producer, name, &output, &source_hash)?;
        summary["controls"].as_array_mut().unwrap().push(result);
        persist(&summary_path, &summary)?;
    }
    let control_paths: Vec<_> = CONTROLS
        .iter()
        .map(|name| output.join("controls").join(format!("{name}.tsv")))
        .collect();
    let control_files = run_verifier(
        &qualifier,
        &qualifier_hash,
        "producer_control_files",
        &output,
        &control_paths,
        VerifyMode::ControlFiles,
    )?;
    summary["verifications"]
        .as_array_mut()
        .unwrap()
        .push(control_files.clone());
    persist(&summary_path, &summary)?;
    if independent["passed"] != true
        || control_files["passed"] != true
        || summary["controls"]
            .as_array()
            .unwrap()
            .iter()
            .any(|item| item["passed"] != true)
    {
        summary["status"] = json!("control_failure");
        summary["finished_utc"] = json!(utc_now());
        persist(&summary_path, &summary)?;
        write_post_call(
            &post_path,
            &summary_path,
            &summary,
            &build_hash,
            &pre_hash,
            &producer,
            &producer_binary_hash,
            &verifier,
            &verifier_template_hash,
            &qualifier,
            &qualifier_hash,
        )?;
        return Err("fixed controls failed; see panel_summary.json".into());
    }
    let mut by_id = BTreeMap::new();
    for fixture in FIXTURES {
        if fixture.id == "p8191_b16_pos" || fixture.id == "p131071_b16_pos" {
            let paths = ["pos", "miss"]
                .iter()
                .map(|label| {
                    by_id
                        .get(&format!("p{}_b8_{label}", fixture.p))
                        .ok_or_else(|| "B8 gate case missing".to_owned())
                        .and_then(selected_path)
                })
                .collect::<Result<Vec<_>, _>>()?;
            let check = run_verifier(
                &qualifier,
                &qualifier_hash,
                &format!("p{}_b8_pair", fixture.p),
                &output,
                &paths,
                VerifyMode::Partial,
            )?;
            let gate = gate_for_prime(fixture.p, &by_id, &check)?;
            summary["verifications"].as_array_mut().unwrap().push(check);
            summary["gates"][fixture.p.to_string()] = gate;
            persist(&summary_path, &summary)?;
        }
        let construction_only =
            fixture.b == 16 && summary["gates"][fixture.p.to_string()]["allow_b16_search"] != true;
        let result = run_case(&producer, fixture, &output, construction_only, &source_hash)?;
        by_id.insert(fixture.id.to_owned(), result.clone());
        summary["cases"].as_array_mut().unwrap().push(result);
        persist(&summary_path, &summary)?;
    }
    let paths = FIXTURES
        .iter()
        .map(|fixture| {
            by_id
                .get(fixture.id)
                .ok_or_else(|| "case missing".to_owned())
                .and_then(selected_path)
        })
        .collect::<Result<Vec<_>, _>>()?;
    let full = run_verifier(
        &qualifier,
        &qualifier_hash,
        "full_panel",
        &output,
        &paths,
        VerifyMode::Full,
    )?;
    summary["verifications"]
        .as_array_mut()
        .unwrap()
        .push(full.clone());
    if full["passed"] == true {
        summary["mutations"] = json!(mutation_probe(
            &qualifier,
            &qualifier_hash,
            &by_id,
            &output
        )?);
    }
    let censors = FIXTURES
        .iter()
        .filter(|fixture| by_id[fixture.id]["selected_case"]["complete"] != true)
        .count();
    let external = FIXTURES
        .iter()
        .filter(|fixture| by_id[fixture.id]["external_status"] == "external_censor")
        .count();
    let mutation_passed = summary["mutations"].as_array().is_some_and(|items| {
        !items.is_empty() && items.iter().all(|item| item["rejected"] == true)
    });
    let status = if full["passed"] != true {
        "verifier_failure"
    } else if !mutation_passed {
        "mutation_failure"
    } else if censors > 0 {
        "verified_with_censors"
    } else {
        "verified_complete"
    };
    summary["complete"] = json!(true);
    summary["finished_utc"] = json!(utc_now());
    summary["censored_cases"] = json!(censors);
    summary["external_censors"] = json!(external);
    summary["status"] = json!(status);
    persist(&summary_path, &summary)?;
    write_post_call(
        &post_path,
        &summary_path,
        &summary,
        &build_hash,
        &pre_hash,
        &producer,
        &producer_binary_hash,
        &verifier,
        &verifier_template_hash,
        &qualifier,
        &qualifier_hash,
    )?;
    println!(
        "{}",
        json!({
            "summary_path": summary_path.display().to_string(), "status": status,
            "censored_cases": censors, "external_censors": external,
            "b16_gates": summary["gates"],
        })
    );
    if full["passed"] == true && mutation_passed {
        Ok(())
    } else {
        Err("verification or mutation checks failed; see panel_summary.json".into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fresh_dir(label: &str) -> PathBuf {
        let path = std::env::temp_dir().join(format!(
            "m61-y-native-{label}-{}-{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir(&path).unwrap();
        path
    }

    #[test]
    fn wait4_transport_and_cap_receipt() {
        let directory = fresh_dir("transport");
        let prefix = directory.join("limits");
        let receipt = external_call(
            &["/bin/cat".into(), "/proc/self/limits".into()],
            &prefix,
            2,
            true,
        )
        .unwrap();
        assert_eq!(receipt["returncode"], 0);
        assert_eq!(receipt["rlimit_as_bytes"], AS_LIMIT);
        assert_eq!(receipt["timed_out"], false);
        assert!(receipt["user_cpu_ns"].as_u64().is_some());
        assert_eq!(read_object(&suffix(&prefix, "call.json")).unwrap(), receipt);
        let observed = fs::read_to_string(suffix(&prefix, "stdout")).unwrap();
        assert!(observed
            .lines()
            .any(|line| line.starts_with("Max address space") && line.contains("2147483648")));
        assert_eq!(
            receipt["stdout_sha256"],
            sha256(&suffix(&prefix, "stdout")).unwrap()
        );
        fs::remove_dir_all(directory).unwrap();
    }

    #[test]
    fn wall_cap_kills_process_group() {
        let directory = fresh_dir("timeout");
        let prefix = directory.join("sleep");
        let receipt = external_call(&["/bin/sleep".into(), "3".into()], &prefix, 1, false).unwrap();
        assert_eq!(receipt["timed_out"], true);
        assert_eq!(receipt["returncode"], -9);
        assert!(receipt["wall_ns"].as_u64().unwrap() < 2_000_000_000);
        fs::remove_dir_all(directory).unwrap();
    }

    #[test]
    fn pre_call_manifest_refuses_replacement() {
        let directory = fresh_dir("manifest");
        let path = directory.join("pre_call_manifest.json");
        create_immutable_manifest(&path, &json!({"phase":"pre_call"})).unwrap();
        let original = sha256(&path).unwrap();
        assert!(create_immutable_manifest(&path, &json!({"phase":"changed"})).is_err());
        assert_eq!(sha256(&path).unwrap(), original);
        assert_eq!(
            fs::metadata(&path).unwrap().permissions().mode() & 0o777,
            0o444
        );
        fs::remove_dir_all(directory).unwrap();
    }
}

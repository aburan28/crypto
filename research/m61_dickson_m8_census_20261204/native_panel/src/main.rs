//! Native transport and independent custody analysis for one frozen m8 census.
//! The separate verifier recomputes the mathematics; this program never
//! interprets a failed child as a certified empty relation set.

use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::ffi::CStr;
use std::fs::{self, File, OpenOptions};
use std::io::Write;
use std::os::unix::{fs::PermissionsExt, process::CommandExt};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::thread;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

const CAP: u64 = 536_870_912;
const DEADLINE: u64 = 120;
const CALL_SCHEMA: &str = "m61-dickson-m8-external-call/v1";
const SUMMARY_SCHEMA: &str = "m61-dickson-m8-panel/v1";

fn study() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("native_panel below study")
        .to_path_buf()
}

fn fail<T>(message: impl Into<String>) -> Result<T, String> {
    Err(message.into())
}

fn check(ok: bool, message: impl Into<String>) -> Result<(), String> {
    if ok {
        Ok(())
    } else {
        fail(message)
    }
}

fn sha256(path: &Path) -> Result<String, String> {
    Ok(format!(
        "{:x}",
        Sha256::digest(fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?)
    ))
}

fn crate_source_hash(crate_path: &Path) -> Result<String, String> {
    let rust: Vec<_> = fs::read_dir(crate_path.join("src"))
        .map_err(|e| format!("{}: {e}", crate_path.display()))?
        .filter_map(Result::ok)
        .filter(|entry| entry.path().extension().and_then(|s| s.to_str()) == Some("rs"))
        .map(|entry| entry.file_name().to_string_lossy().into_owned())
        .collect();
    check(
        rust == ["main.rs"] && !crate_path.join("build.rs").exists(),
        format!(
            "{}: unexpected source manifest {rust:?}",
            crate_path.display()
        ),
    )?;
    let files = [
        crate_path.join("src/main.rs"),
        crate_path.join("Cargo.toml"),
        crate_path.join("Cargo.lock"),
    ];
    let mut hash = Sha256::new();
    for (i, path) in files.iter().enumerate() {
        if i != 0 {
            hash.update([0]);
        }
        hash.update(fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?);
    }
    Ok(format!("{:x}", hash.finalize()))
}

fn suffix(prefix: &Path, extension: &str) -> PathBuf {
    PathBuf::from(format!("{}.{extension}", prefix.display()))
}

fn read_json(path: &Path) -> Result<Value, String> {
    let bytes = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let value: Value =
        serde_json::from_slice(&bytes).map_err(|e| format!("{}: {e}", path.display()))?;
    check(
        value.is_object(),
        format!("{}: JSON object required", path.display()),
    )?;
    Ok(value)
}

fn one_line_json(path: &Path) -> Result<Value, String> {
    let source = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let line = source.trim();
    check(
        !line.is_empty() && !line.contains('\n'),
        format!("{}: exactly one JSON line required", path.display()),
    )?;
    let value: Value =
        serde_json::from_str(line).map_err(|e| format!("{}: {e}", path.display()))?;
    check(
        value.is_object(),
        format!("{}: JSON object required", path.display()),
    )?;
    Ok(value)
}

fn atomic_json(path: &Path, value: &Value) -> Result<(), String> {
    let temporary = path.with_extension("tmp");
    let mut bytes = serde_json::to_vec_pretty(value).map_err(|e| e.to_string())?;
    bytes.push(b'\n');
    fs::write(&temporary, bytes).map_err(|e| format!("{}: {e}", temporary.display()))?;
    fs::rename(&temporary, path).map_err(|e| format!("{}: {e}", path.display()))
}

fn immutable_json(path: &Path, value: &Value) -> Result<(), String> {
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|e| format!("refuse manifest replacement {}: {e}", path.display()))?;
    let mut bytes = serde_json::to_vec_pretty(value).map_err(|e| e.to_string())?;
    bytes.push(b'\n');
    file.write_all(&bytes).map_err(|e| e.to_string())?;
    file.sync_all().map_err(|e| e.to_string())?;
    fs::set_permissions(path, fs::Permissions::from_mode(0o444))
        .map_err(|e| format!("{}: {e}", path.display()))
}

fn utc_now() -> String {
    let elapsed = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("system clock");
    let seconds = elapsed.as_secs() as libc::time_t;
    let mut tm: libc::tm = unsafe { std::mem::zeroed() };
    unsafe { libc::gmtime_r(&seconds, &mut tm) };
    format!(
        "{:04}-{:02}-{:02}T{:02}:{:02}:{:02}.{:09}+00:00",
        tm.tm_year + 1900,
        tm.tm_mon + 1,
        tm.tm_mday,
        tm.tm_hour,
        tm.tm_min,
        tm.tm_sec,
        elapsed.subsec_nanos()
    )
}

fn run_git(repo: &Path, args: &[&str]) -> Result<String, String> {
    let result = Command::new("git")
        .args(args)
        .current_dir(repo)
        .output()
        .map_err(|e| format!("git {}: {e}", args.join(" ")))?;
    check(
        result.status.success(),
        format!(
            "git {}: {}",
            args.join(" "),
            String::from_utf8_lossy(&result.stderr).trim()
        ),
    )?;
    Ok(String::from_utf8_lossy(&result.stdout).trim().to_owned())
}

fn frozen_source(study: &Path) -> Result<String, String> {
    let repo = study
        .parent()
        .and_then(Path::parent)
        .ok_or("study outside repo")?;
    let paths = [
        "research/m61_dickson_m8_census_20261204/PROTOCOL.md",
        "research/m61_dickson_m8_census_20261204/producer",
        "research/m61_dickson_m8_census_20261204/verifier",
        "research/m61_dickson_m8_census_20261204/native_panel",
    ];
    let mut args = vec!["status", "--porcelain", "--"];
    args.extend(paths);
    check(
        run_git(repo, &args)?.is_empty(),
        "scientific source has uncommitted changes",
    )?;
    for path in paths {
        check(
            !run_git(repo, &["ls-files", "--", path])?.is_empty(),
            format!("scientific source untracked: {path}"),
        )?;
    }
    run_git(repo, &["rev-parse", "HEAD"])
}

fn host() -> Value {
    let mut uname: libc::utsname = unsafe { std::mem::zeroed() };
    let platform = if unsafe { libc::uname(&mut uname) } == 0 {
        let to_string = |item: &[libc::c_char]| {
            unsafe { CStr::from_ptr(item.as_ptr()) }
                .to_string_lossy()
                .into_owned()
        };
        format!(
            "{}-{}-{}",
            to_string(&uname.sysname),
            to_string(&uname.release),
            to_string(&uname.machine)
        )
    } else {
        "unknown".into()
    };
    let cpu_model = fs::read_to_string("/proc/cpuinfo").ok().and_then(|s| {
        s.lines().find_map(|line| {
            line.strip_prefix("model name").and_then(|rest| {
                rest.split_once(':')
                    .map(|(_, value)| value.trim().to_owned())
            })
        })
    });
    let rustc = Command::new("rustc")
        .arg("--version")
        .output()
        .ok()
        .filter(|o| o.status.success())
        .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_owned());
    json!({"platform":platform, "cpu_model":cpu_model,
        "logical_cpus":thread::available_parallelism().ok().map(|n|n.get()),
        "rustc":rustc,"runner_language":"rust","threads":1})
}

fn time_ns(value: libc::timeval) -> u64 {
    (value.tv_sec as u64)
        .saturating_mul(1_000_000_000)
        .saturating_add((value.tv_usec as u64).saturating_mul(1000))
}

fn status_code(raw: libc::c_int) -> Option<i32> {
    if libc::WIFEXITED(raw) {
        Some(libc::WEXITSTATUS(raw))
    } else if libc::WIFSIGNALED(raw) {
        Some(-libc::WTERMSIG(raw))
    } else {
        None
    }
}

fn external_call(command: &[String], prefix: &Path) -> Result<Value, String> {
    external_call_with_deadline(command, prefix, Duration::from_secs(DEADLINE))
}

fn external_call_with_deadline(
    command: &[String],
    prefix: &Path,
    deadline: Duration,
) -> Result<Value, String> {
    check(!command.is_empty(), "empty external command")?;
    let stdout_path = suffix(prefix, "stdout");
    let stderr_path = suffix(prefix, "stderr");
    let stdout = File::create(&stdout_path).map_err(|e| e.to_string())?;
    let stderr = File::create(&stderr_path).map_err(|e| e.to_string())?;
    let start = Instant::now();
    let mut process = Command::new(&command[0]);
    process
        .args(&command[1..])
        .stdout(Stdio::from(stdout))
        .stderr(Stdio::from(stderr))
        .env("RAYON_NUM_THREADS", "1")
        .env("OMP_NUM_THREADS", "1");
    unsafe {
        process.pre_exec(|| {
            if libc::setsid() == -1 {
                return Err(std::io::Error::last_os_error());
            }
            let cap = libc::rlimit {
                rlim_cur: CAP,
                rlim_max: CAP,
            };
            if libc::setrlimit(libc::RLIMIT_AS, &cap) == -1 {
                return Err(std::io::Error::last_os_error());
            }
            Ok(())
        });
    }
    let mut timed_out = false;
    let mut error: Option<String> = None;
    let mut returncode: Option<i32> = None;
    let mut usage: Option<libc::rusage> = None;
    match process.spawn() {
        Ok(child) => {
            let pid = child.id() as libc::pid_t;
            loop {
                let mut status: libc::c_int = 0;
                let mut child_usage: libc::rusage = unsafe { std::mem::zeroed() };
                let code =
                    unsafe { libc::wait4(pid, &mut status, libc::WNOHANG, &mut child_usage) };
                if code == pid {
                    returncode = status_code(status);
                    usage = Some(child_usage);
                    break;
                }
                if code == -1 {
                    error = Some(format!("wait4: {}", std::io::Error::last_os_error()));
                    unsafe { libc::kill(-pid, libc::SIGKILL) };
                    break;
                }
                if start.elapsed() >= deadline {
                    timed_out = true;
                    unsafe { libc::kill(-pid, libc::SIGKILL) };
                    let code = unsafe { libc::wait4(pid, &mut status, 0, &mut child_usage) };
                    if code == pid {
                        returncode = status_code(status);
                        usage = Some(child_usage);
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
                .map_err(|e| e.to_string())?;
        }
    }
    let receipt = json!({"schema":CALL_SCHEMA,"command":command,
        "deadline_seconds":deadline.as_secs(),"rlimit_as_bytes":CAP,
        "thread_env":{"RAYON_NUM_THREADS":"1","OMP_NUM_THREADS":"1"},
        "wall_ns":start.elapsed().as_nanos().min(u64::MAX as u128) as u64,
        "timed_out":timed_out,"returncode":returncode,"error":error,
        "user_cpu_ns":usage.as_ref().map(|u| time_ns(u.ru_utime)),
        "system_cpu_ns":usage.as_ref().map(|u| time_ns(u.ru_stime)),
        "peak_rss_kib":usage.as_ref().map(|u| u.ru_maxrss.max(0) as u64),
        "stdout_sha256":sha256(&stdout_path)?,"stderr_sha256":sha256(&stderr_path)?});
    atomic_json(&suffix(prefix, "call.json"), &receipt)?;
    Ok(receipt)
}

fn succeeded(call: &Value) -> bool {
    call["returncode"] == 0 && call["timed_out"] == false && call["error"].is_null()
}

fn run_checked(
    binary: &Path,
    expected_hash: &str,
    args: &[&str],
    prefix: &Path,
) -> Result<Value, String> {
    check(
        sha256(binary)? == expected_hash,
        format!("{} changed before call", binary.display()),
    )?;
    let mut command = vec![binary.display().to_string()];
    command.extend(args.iter().map(|s| s.to_string()));
    let mut receipt = external_call(&command, prefix)?;
    let after = sha256(binary)?;
    receipt["binary_sha256_after_call"] = json!(after);
    receipt["binary_changed_after_call"] = json!(after != expected_hash);
    atomic_json(&suffix(prefix, "call.json"), &receipt)?;
    Ok(receipt)
}

fn executable(path: &Path) -> bool {
    path.is_file() && fs::metadata(path).is_ok_and(|m| m.permissions().mode() & 0o111 != 0)
}

fn run(args: &[String]) -> Result<(), String> {
    if args.len() != 3 {
        return fail("usage: run PRODUCER VERIFIER OUTPUT");
    }
    let here = study();
    let source_head = frozen_source(&here)?;
    let producer = fs::canonicalize(&args[0]).map_err(|e| format!("producer: {e}"))?;
    let verifier_template = fs::canonicalize(&args[1]).map_err(|e| format!("verifier: {e}"))?;
    check(
        executable(&producer) && executable(&verifier_template),
        "both binaries must be executable",
    )?;
    let requested = PathBuf::from(&args[2]);
    if requested.exists() {
        check(
            requested.is_dir()
                && fs::read_dir(&requested)
                    .map_err(|e| e.to_string())?
                    .next()
                    .is_none(),
            "output must be a new or empty directory",
        )?;
    }
    fs::create_dir_all(&requested).map_err(|e| e.to_string())?;
    let output = fs::canonicalize(&requested).map_err(|e| e.to_string())?;
    for name in ["custody", "qualifier", "checks"] {
        fs::create_dir(output.join(name)).map_err(|e| e.to_string())?;
    }
    let build_path = output.join("custody/build_manifest.json");
    let pre_path = output.join("custody/pre_call_manifest.json");
    let post_path = output.join("custody/post_call_manifest.json");
    let summary_path = output.join("panel_summary.json");
    let qualifier = output.join("qualifier/verifier");
    let producer_source = crate_source_hash(&here.join("producer"))?;
    let verifier_source = crate_source_hash(&here.join("verifier"))?;
    let runner_source = crate_source_hash(&here.join("native_panel"))?;
    let protocol_hash = sha256(&here.join("PROTOCOL.md"))?;
    let producer_binary_hash = sha256(&producer)?;
    let verifier_template_hash = sha256(&verifier_template)?;
    immutable_json(
        &build_path,
        &json!({
        "schema":"m61-dickson-m8-build-manifest/v1","phase":"build",
        "recorded_utc":utc_now(),"source_head":source_head,
        "protocol_sha256":protocol_hash,"producer_source_sha256":producer_source,
        "verifier_source_sha256":verifier_source,"runner_source_sha256":runner_source,
        "producer_binary":producer.display().to_string(),
        "producer_binary_sha256":producer_binary_hash,
        "verifier_template_binary":verifier_template.display().to_string(),
        "verifier_template_binary_sha256":verifier_template_hash}),
    )?;
    let build_hash = sha256(&build_path)?;
    fs::copy(&verifier_template, &qualifier).map_err(|e| e.to_string())?;
    fs::set_permissions(&qualifier, fs::Permissions::from_mode(0o555))
        .map_err(|e| e.to_string())?;
    let qualifier_hash = sha256(&qualifier)?;
    check(
        qualifier_hash == verifier_template_hash,
        "copied qualifier differs from template",
    )?;
    immutable_json(
        &pre_path,
        &json!({
        "schema":"m61-dickson-m8-pre-call-manifest/v1","phase":"pre_call",
        "recorded_utc":utc_now(),"source_head":source_head,
        "build_manifest_path":build_path.display().to_string(),
        "build_manifest_sha256":build_hash,
        "qualifier_binary":qualifier.display().to_string(),
        "qualifier_binary_sha256":qualifier_hash,"qualifier_mode":"0555",
        "producer_binary_sha256":producer_binary_hash,
        "verifier_template_binary_sha256":verifier_template_hash}),
    )?;
    let pre_hash = sha256(&pre_path)?;
    let mut summary = json!({
        "schema":SUMMARY_SCHEMA,"source_head":source_head,
        "started_utc":utc_now(),"finished_utc":null,"finished":false,
        "status":"running","reason":null,"host":host(),
        "protocol_sha256":protocol_hash,"producer_source_sha256":producer_source,
        "verifier_source_sha256":verifier_source,"runner_source_sha256":runner_source,
        "source_hash_format":"SHA256(src/main.rs || NUL || Cargo.toml || NUL || Cargo.lock)",
        "producer_binary":producer.display().to_string(),
        "producer_binary_sha256":producer_binary_hash,
        "verifier_template_binary":verifier_template.display().to_string(),
        "verifier_template_binary_sha256":verifier_template_hash,
        "qualifier_binary":qualifier.display().to_string(),
        "qualifier_binary_sha256":qualifier_hash,
        "build_manifest_path":build_path.display().to_string(),
        "build_manifest_sha256":build_hash,
        "pre_call_manifest_path":pre_path.display().to_string(),
        "pre_call_manifest_sha256":pre_hash,
        "post_call_manifest_path":post_path.display().to_string(),
        "calls":[],"producer_receipt_path":null,"producer_receipt_sha256":null,
        "producer_record":null,"verifier_record":null,
    });
    atomic_json(&summary_path, &summary)?;
    let mut status = "undetermined";
    let mut reason: Option<String> = None;
    let mut producer_record: Option<Value> = None;
    let mut verifier_record: Option<Value> = None;
    let calls = [
        (
            "verifier_self_check",
            qualifier.as_path(),
            qualifier_hash.as_str(),
            vec!["self-check"],
            output.join("checks/verifier_self_check"),
        ),
        (
            "producer_self_check",
            producer.as_path(),
            producer_binary_hash.as_str(),
            vec!["self-check"],
            output.join("checks/producer_self_check"),
        ),
    ];
    for (label, binary, expected_hash, call_args, prefix) in calls {
        let call = match run_checked(binary, expected_hash, &call_args, &prefix) {
            Ok(call) => call,
            Err(error) => {
                reason = Some(format!("{label}_transport_failure:{error}"));
                break;
            }
        };
        summary["calls"]
            .as_array_mut()
            .unwrap()
            .push(json!({"name":label,"call":call}));
        atomic_json(&summary_path, &summary)?;
        if !succeeded(&call) || call["binary_changed_after_call"] == true {
            reason = Some(format!("{label}_process_failure"));
            break;
        }
        let record = one_line_json(&suffix(&prefix, "stdout"));
        let schema = if label == "verifier_self_check" {
            "m61-dickson-m8-verifier-self-check/v1"
        } else {
            "m61-dickson-m8-producer-self-check/v1"
        };
        if !record.as_ref().is_ok_and(|value| {
            value["schema"] == schema
                && value["passed"] == true
                && value["source_sha256"]
                    == if label == "verifier_self_check" {
                        verifier_source.as_str()
                    } else {
                        producer_source.as_str()
                    }
        }) {
            reason = Some(format!("{label}_malformed_or_failed"));
            break;
        }
    }
    if reason.is_none() {
        let prefix = output.join("census");
        let call = match run_checked(
            &producer,
            &producer_binary_hash,
            &["census", prefix.to_str().ok_or("nonutf8 prefix")?],
            &prefix,
        ) {
            Ok(call) => Some(call),
            Err(error) => {
                reason = Some(format!("census_transport_failure:{error}"));
                None
            }
        };
        if let Some(call) = call {
            summary["calls"]
                .as_array_mut()
                .unwrap()
                .push(json!({"name":"census","call":call}));
            atomic_json(&summary_path, &summary)?;
            let path = suffix(&prefix, "json");
            if path.is_file() {
                summary["producer_receipt_path"] = json!(path.display().to_string());
                summary["producer_receipt_sha256"] = json!(sha256(&path)?);
            }
            if !succeeded(&call) || call["binary_changed_after_call"] == true {
                reason = Some(if call["timed_out"] == true {
                    "census_wall_timeout".into()
                } else {
                    "census_process_failure".into()
                });
            } else {
                match read_json(&path) {
                    Ok(record)
                        if record["schema"] == "m61-dickson-m8-census/v1"
                            && record["status"] == "complete"
                            && record["source_sha256"] == producer_source =>
                    {
                        producer_record = Some(record);
                    }
                    Ok(record) if record["status"] == "ineligible" => {
                        reason = Some(format!(
                            "census_ineligible:{}",
                            record["reason"].as_str().unwrap_or("unspecified")
                        ));
                        producer_record = Some(record);
                    }
                    _ => reason = Some("census_receipt_missing_malformed_or_ineligible".into()),
                }
            }
        }
    }
    if reason.is_none() {
        let census_path = output.join("census.json");
        let prefix = output.join("checks/verify");
        let call = match run_checked(
            &qualifier,
            &qualifier_hash,
            &["verify", census_path.to_str().ok_or("nonutf8 census path")?],
            &prefix,
        ) {
            Ok(call) => Some(call),
            Err(error) => {
                reason = Some(format!("verify_transport_failure:{error}"));
                None
            }
        };
        if let Some(call) = call {
            summary["calls"]
                .as_array_mut()
                .unwrap()
                .push(json!({"name":"verify","call":call}));
            atomic_json(&summary_path, &summary)?;
            if !succeeded(&call) || call["binary_changed_after_call"] == true {
                reason = Some(if call["timed_out"] == true {
                    "verifier_wall_timeout".into()
                } else {
                    "verifier_process_failure".into()
                });
            } else {
                match one_line_json(&suffix(&prefix, "stdout")) {
                    Ok(record)
                        if record["schema"] == "m61-dickson-m8-verifier-replay/v1"
                            && record["passed"] == true
                            && record["source_sha256"] == verifier_source
                            && record["unique_rows"]
                                == producer_record.as_ref().unwrap()["unique_rows"]
                            && record["rank"] == producer_record.as_ref().unwrap()["rank"] =>
                    {
                        verifier_record = Some(record);
                        status = "verified_complete";
                    }
                    _ => reason = Some("verifier_receipt_malformed_or_mismatch".into()),
                }
            }
        }
    }
    let producer_post_hash = sha256(&producer)?;
    let template_post_hash = sha256(&verifier_template)?;
    let qualifier_post_hash = sha256(&qualifier)?;
    if producer_post_hash != producer_binary_hash
        || template_post_hash != verifier_template_hash
        || qualifier_post_hash != qualifier_hash
    {
        status = "undetermined";
        reason = Some(match reason {
            Some(prior) => format!("{prior};post_call_binary_mismatch"),
            None => "post_call_binary_mismatch".to_owned(),
        });
    }
    summary["post_call_producer_binary_sha256"] = json!(producer_post_hash);
    summary["post_call_verifier_template_binary_sha256"] = json!(template_post_hash);
    summary["post_call_qualifier_binary_sha256"] = json!(qualifier_post_hash);
    summary["finished"] = json!(true);
    summary["finished_utc"] = json!(utc_now());
    summary["status"] = json!(status);
    summary["reason"] = json!(reason);
    summary["producer_record"] = json!(producer_record);
    summary["verifier_record"] = json!(verifier_record);
    atomic_json(&summary_path, &summary)?;
    immutable_json(
        &post_path,
        &json!({
        "schema":"m61-dickson-m8-post-call-manifest/v1","phase":"post_call",
        "recorded_utc":utc_now(),"source_head":source_head,
        "status":status,"reason":reason,"summary_path":summary_path.display().to_string(),
        "summary_sha256":sha256(&summary_path)?,
        "build_manifest_sha256":build_hash,
        "pre_call_manifest_sha256":pre_hash,
        "producer_binary_sha256":producer_binary_hash,
        "verifier_template_binary_sha256":verifier_template_hash,
        "qualifier_binary_sha256":qualifier_hash,
        "post_call_producer_binary_sha256":producer_post_hash,
        "post_call_verifier_template_binary_sha256":template_post_hash,
        "post_call_qualifier_binary_sha256":qualifier_post_hash}),
    )?;
    println!(
        "{}",
        json!({"summary_path":summary_path.display().to_string(),
        "status":status,"reason":reason})
    );
    if status == "verified_complete" {
        Ok(())
    } else {
        fail(format!(
            "panel {status}: {}",
            reason.unwrap_or_else(|| "unspecified".into())
        ))
    }
}

fn receipt(prefix: &Path, stated: &Value) -> Result<Value, String> {
    let actual = read_json(&suffix(prefix, "call.json"))?;
    check(
        actual == *stated && actual["schema"] == CALL_SCHEMA,
        format!("{}: call summary/receipt mismatch", prefix.display()),
    )?;
    check(
        actual["deadline_seconds"] == DEADLINE
            && actual["rlimit_as_bytes"] == CAP
            && actual["thread_env"] == json!({"RAYON_NUM_THREADS":"1","OMP_NUM_THREADS":"1"}),
        format!("{}: call cap/environment changed", prefix.display()),
    )?;
    for extension in ["stdout", "stderr"] {
        let path = suffix(prefix, extension);
        check(
            actual[format!("{extension}_sha256")] == sha256(&path)?,
            format!("{}: raw hash mismatch", path.display()),
        )?;
    }
    for key in ["wall_ns", "user_cpu_ns", "system_cpu_ns", "peak_rss_kib"] {
        check(
            actual[key].is_null() || actual[key].as_u64().is_some(),
            format!("{}: {key} malformed", prefix.display()),
        )?;
    }
    check(actual["timed_out"].is_boolean(), "timeout Boolean missing")?;
    Ok(actual)
}

fn manifest_mode(path: &Path, expected: u32) -> Result<(), String> {
    let mode = fs::metadata(path)
        .map_err(|e| format!("{}: {e}", path.display()))?
        .permissions()
        .mode()
        & 0o777;
    check(
        mode == expected,
        format!("{}: mode {mode:o} expected {expected:o}", path.display()),
    )
}

fn analyze(args: &[String]) -> Result<(), String> {
    if args.len() != 1 {
        return fail("usage: analyze OUTPUT");
    }
    let panel = fs::canonicalize(&args[0]).map_err(|e| e.to_string())?;
    let study = study();
    let summary_path = panel.join("panel_summary.json");
    let summary = read_json(&summary_path)?;
    check(
        summary["schema"] == SUMMARY_SCHEMA && summary["finished"] == true,
        "panel not finished",
    )?;
    let build_path = panel.join("custody/build_manifest.json");
    let pre_path = panel.join("custody/pre_call_manifest.json");
    let post_path = panel.join("custody/post_call_manifest.json");
    let qualifier = panel.join("qualifier/verifier");
    let build = read_json(&build_path)?;
    let pre = read_json(&pre_path)?;
    let post = read_json(&post_path)?;
    for path in [&build_path, &pre_path, &post_path] {
        manifest_mode(path, 0o444)?;
    }
    manifest_mode(&qualifier, 0o555)?;
    check(
        build["schema"] == "m61-dickson-m8-build-manifest/v1"
            && pre["schema"] == "m61-dickson-m8-pre-call-manifest/v1"
            && post["schema"] == "m61-dickson-m8-post-call-manifest/v1"
            && build["phase"] == "build"
            && pre["phase"] == "pre_call"
            && post["phase"] == "post_call",
        "manifest schema/phase changed",
    )?;
    let build_hash = sha256(&build_path)?;
    let pre_hash = sha256(&pre_path)?;
    let qualifier_hash = sha256(&qualifier)?;
    let producer_path = PathBuf::from(
        summary["producer_binary"]
            .as_str()
            .ok_or("producer path absent")?,
    );
    let template_path = PathBuf::from(
        summary["verifier_template_binary"]
            .as_str()
            .ok_or("verifier template path absent")?,
    );
    let producer_post_hash = sha256(&producer_path)?;
    let template_post_hash = sha256(&template_path)?;
    let producer_binary_hash = summary["producer_binary_sha256"]
        .as_str()
        .ok_or("producer binary hash absent")?;
    let template_hash = summary["verifier_template_binary_sha256"]
        .as_str()
        .ok_or("verifier template hash absent")?;
    let protocol_hash = sha256(&study.join("PROTOCOL.md"))?;
    let producer_source = crate_source_hash(&study.join("producer"))?;
    let verifier_source = crate_source_hash(&study.join("verifier"))?;
    let runner_source = crate_source_hash(&study.join("native_panel"))?;
    check(
        summary["source_hash_format"]
            == "SHA256(src/main.rs || NUL || Cargo.toml || NUL || Cargo.lock)"
            && summary["protocol_sha256"] == protocol_hash
            && summary["producer_source_sha256"] == producer_source
            && summary["verifier_source_sha256"] == verifier_source
            && summary["runner_source_sha256"] == runner_source,
        "frozen protocol/source hash mismatch",
    )?;
    check(
        build["source_head"] == summary["source_head"]
            && pre["source_head"] == summary["source_head"]
            && post["source_head"] == summary["source_head"]
            && build["protocol_sha256"] == protocol_hash
            && build["producer_source_sha256"] == producer_source
            && build["verifier_source_sha256"] == verifier_source
            && build["runner_source_sha256"] == runner_source,
        "manifest source/head mismatch",
    )?;
    check(
        summary["build_manifest_path"] == build_path.to_string_lossy().as_ref()
            && summary["pre_call_manifest_path"] == pre_path.to_string_lossy().as_ref()
            && summary["post_call_manifest_path"] == post_path.to_string_lossy().as_ref()
            && summary["qualifier_binary"] == qualifier.to_string_lossy().as_ref()
            && summary["build_manifest_sha256"] == build_hash
            && summary["pre_call_manifest_sha256"] == pre_hash
            && summary["qualifier_binary_sha256"] == pre["qualifier_binary_sha256"]
            && summary["post_call_producer_binary_sha256"] == producer_post_hash
            && summary["post_call_verifier_template_binary_sha256"] == template_post_hash
            && summary["post_call_qualifier_binary_sha256"] == qualifier_hash,
        "summary manifest/binary custody mismatch",
    )?;
    check(
        build["producer_binary"] == summary["producer_binary"]
            && build["producer_binary_sha256"] == producer_binary_hash
            && build["verifier_template_binary"] == summary["verifier_template_binary"]
            && build["verifier_template_binary_sha256"] == template_hash
            && pre["build_manifest_path"] == build_path.to_string_lossy().as_ref()
            && pre["build_manifest_sha256"] == build_hash
            && pre["qualifier_binary"] == qualifier.to_string_lossy().as_ref()
            && pre["qualifier_binary_sha256"] == summary["qualifier_binary_sha256"]
            && pre["qualifier_mode"] == "0555"
            && pre["producer_binary_sha256"] == producer_binary_hash
            && pre["verifier_template_binary_sha256"] == template_hash,
        "build/pre-call manifest mismatch",
    )?;
    check(
        post["status"] == summary["status"]
            && post["reason"] == summary["reason"]
            && post["summary_path"] == summary_path.to_string_lossy().as_ref()
            && post["summary_sha256"] == sha256(&summary_path)?
            && post["build_manifest_sha256"] == build_hash
            && post["pre_call_manifest_sha256"] == pre_hash
            && post["producer_binary_sha256"] == producer_binary_hash
            && post["verifier_template_binary_sha256"] == template_hash
            && post["qualifier_binary_sha256"] == summary["qualifier_binary_sha256"]
            && post["post_call_producer_binary_sha256"] == producer_post_hash
            && post["post_call_verifier_template_binary_sha256"] == template_post_hash
            && post["post_call_qualifier_binary_sha256"] == qualifier_hash,
        "post-call manifest mismatch",
    )?;
    let listed = summary["calls"].as_array().ok_or("call list absent")?;
    check(listed.len() <= 4, "unexpected call count")?;
    if listed.is_empty() {
        check(
            summary["status"] == "undetermined",
            "complete panel has no calls",
        )?;
    }
    let expected = [
        "verifier_self_check",
        "producer_self_check",
        "census",
        "verify",
    ];
    let mut calls = Vec::new();
    for (item, name) in listed.iter().zip(expected) {
        check(item["name"] == name, "call name/order changed")?;
        let prefix = if name == "census" {
            panel.join(name)
        } else {
            panel.join("checks").join(name)
        };
        let call = receipt(&prefix, &item["call"])?;
        let command = match name {
            "verifier_self_check" => json!([qualifier.display().to_string(), "self-check"]),
            "producer_self_check" => json!([producer_path.display().to_string(), "self-check"]),
            "census" => json!([
                producer_path.display().to_string(),
                "census",
                prefix.display().to_string()
            ]),
            _ => json!([
                qualifier.display().to_string(),
                "verify",
                panel.join("census.json").display().to_string()
            ]),
        };
        check(
            call["command"] == command,
            format!("{name}: command changed"),
        )?;
        let expected_hash = if name == "producer_self_check" || name == "census" {
            producer_binary_hash
        } else {
            summary["qualifier_binary_sha256"]
                .as_str()
                .ok_or("qualifier binary hash absent")?
        };
        let observed_hash = call["binary_sha256_after_call"]
            .as_str()
            .ok_or("call binary hash absent")?;
        check(
            call["binary_changed_after_call"] == (observed_hash != expected_hash),
            format!("{name}: call binary mutation flag inconsistent"),
        )?;
        calls.push(call);
    }
    let status = summary["status"].as_str().ok_or("status absent")?;
    check(
        ["verified_complete", "undetermined"].contains(&status),
        "unknown status",
    )?;
    let census_path = panel.join("census.json");
    if census_path.is_file() {
        check(
            summary["producer_receipt_path"] == census_path.to_string_lossy().as_ref()
                && summary["producer_receipt_sha256"] == sha256(&census_path)?,
            "raw census receipt hash/path mismatch",
        )?;
        if !summary["producer_record"].is_null() {
            check(
                summary["producer_record"] == read_json(&census_path)?,
                "stored census record mismatch",
            )?;
        }
    } else {
        check(
            summary["producer_receipt_path"].is_null()
                && summary["producer_receipt_sha256"].is_null(),
            "census receipt claimed but absent",
        )?;
    }
    if !summary["verifier_record"].is_null() {
        check(
            summary["verifier_record"] == one_line_json(&panel.join("checks/verify.stdout"))?,
            "stored verifier record mismatch",
        )?;
    }
    for (idx, schema, source) in [
        (0, "m61-dickson-m8-verifier-self-check/v1", &verifier_source),
        (1, "m61-dickson-m8-producer-self-check/v1", &producer_source),
    ] {
        if let Some(call) = calls.get(idx) {
            if succeeded(call) {
                let name = expected[idx];
                if status == "verified_complete" {
                    let value =
                        one_line_json(&panel.join("checks").join(format!("{name}.stdout")))?;
                    check(
                        value["schema"] == schema
                            && value["passed"] == true
                            && value["source_sha256"] == source.as_str(),
                        format!("{name}: self-check output mismatch"),
                    )?;
                }
            }
        }
    }
    if status == "verified_complete" {
        check(
            listed.len() == 4
                && calls
                    .iter()
                    .all(|call| succeeded(call) && call["binary_changed_after_call"] == false)
                && summary["reason"].is_null()
                && producer_binary_hash == producer_post_hash
                && template_hash == template_post_hash
                && summary["qualifier_binary_sha256"] == qualifier_hash,
            "verified status without all successful calls",
        )?;
        let producer_record = read_json(&census_path)?;
        let verifier_record = one_line_json(&panel.join("checks/verify.stdout"))?;
        check(
            producer_record["schema"] == "m61-dickson-m8-census/v1"
                && producer_record["status"] == "complete"
                && producer_record["source_sha256"] == producer_source
                && summary["producer_receipt_path"] == census_path.to_string_lossy().as_ref()
                && summary["producer_receipt_sha256"] == sha256(&census_path)?
                && summary["producer_record"] == producer_record,
            "producer receipt identity mismatch",
        )?;
        check(
            verifier_record["schema"] == "m61-dickson-m8-verifier-replay/v1"
                && verifier_record["passed"] == true
                && verifier_record["source_sha256"] == verifier_source
                && verifier_record["unique_rows"] == producer_record["unique_rows"]
                && verifier_record["rank"] == producer_record["rank"]
                && summary["verifier_record"] == verifier_record,
            "independent verifier output mismatch",
        )?;
    } else {
        check(
            summary["reason"].as_str().is_some_and(|s| !s.is_empty()),
            "censor has no reason",
        )?;
    }
    println!(
        "{}",
        json!({"schema":"m61-dickson-m8-panel-analysis/v1",
        "source_head":summary["source_head"],"status":status,
        "reason":summary["reason"],"producer":summary["producer_record"],
        "verifier":summary["verifier_record"],"calls":listed.len(),
        "custody_valid":true})
    );
    Ok(())
}

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let result = match args.split_first() {
        Some((command, tail)) if command == "run" => run(tail),
        Some((command, tail)) if command == "analyze" => analyze(tail),
        _ => {
            fail("usage: m61-dickson-m8-native-panel run PRODUCER VERIFIER OUTPUT | analyze OUTPUT")
        }
    };
    if let Err(e) = result {
        eprintln!("M8_PANEL_ERROR {e}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp(label: &str) -> PathBuf {
        let path = std::env::temp_dir().join(format!(
            "m8-panel-{label}-{}-{}",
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
    fn immutable_manifest_refuses_replacement() {
        let dir = temp("manifest");
        let path = dir.join("pre_call_manifest.json");
        immutable_json(&path, &json!({"phase":"pre_call"})).unwrap();
        assert_eq!(
            fs::metadata(&path).unwrap().permissions().mode() & 0o777,
            0o444
        );
        assert!(immutable_json(&path, &json!({"phase":"replaced"})).is_err());
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn wait4_cap_and_raw_mutation_rejection() {
        let dir = temp("transport");
        let prefix = dir.join("true");
        let call = external_call(&["/bin/true".into()], &prefix).unwrap();
        assert_eq!(call["returncode"], 0);
        assert_eq!(call["rlimit_as_bytes"], CAP);
        assert!(receipt(&prefix, &call).is_ok());
        fs::write(suffix(&prefix, "stdout"), b"mutated").unwrap();
        assert!(receipt(&prefix, &call).is_err());
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn nonzero_process_is_not_success() {
        let dir = temp("timeout");
        let prefix = dir.join("sleep");
        let call = external_call(&["/bin/false".into()], &prefix).unwrap();
        assert!(!succeeded(&call));
        assert_eq!(call["returncode"], 1);
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn short_test_deadline_kills_child() {
        let dir = temp("timeout");
        let prefix = dir.join("sleep");
        let call = external_call_with_deadline(
            &["/bin/sleep".into(), "2".into()],
            &prefix,
            Duration::from_millis(30),
        )
        .unwrap();
        assert_eq!(call["timed_out"], true);
        assert_ne!(call["returncode"], 0);
        assert!(call["wall_ns"].as_u64().unwrap() < 1_000_000_000);
        fs::remove_dir_all(dir).unwrap();
    }
}

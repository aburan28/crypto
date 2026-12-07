//! Native custody runner for one bounded E40/Dickson coordinate-filter panel.
//! Mathematics is independently checked by the separate verifier executable.

use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::fs::{self, File, OpenOptions};
use std::io::Write;
use std::os::unix::{fs::PermissionsExt, process::CommandExt};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::thread;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

const INPUT_SHA256: &str = "8aaa84d1abc6d8082348c9a62902377468d95e01661f1e0560af022b3d214cd1";
const AS_BYTES: libc::rlim_t = 536_870_912;
const WALL_SECONDS: u64 = 10;

fn check(condition: bool, message: impl Into<String>) -> Result<(), String> {
    if condition {
        Ok(())
    } else {
        Err(message.into())
    }
}
fn sha(path: &Path) -> Result<String, String> {
    let bytes = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(format!("{:x}", Sha256::digest(bytes)))
}
fn utc_stamp() -> String {
    let elapsed = SystemTime::now().duration_since(UNIX_EPOCH).unwrap();
    format!(
        "{}.{:09} UTC seconds since epoch",
        elapsed.as_secs(),
        elapsed.subsec_nanos()
    )
}
fn write_new(path: &Path, value: &Value, mode: u32) -> Result<(), String> {
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|e| format!("refuse replacement {}: {e}", path.display()))?;
    let mut bytes = serde_json::to_vec_pretty(value).map_err(|e| e.to_string())?;
    bytes.push(b'\n');
    file.write_all(&bytes).map_err(|e| e.to_string())?;
    file.sync_all().map_err(|e| e.to_string())?;
    fs::set_permissions(path, fs::Permissions::from_mode(mode))
        .map_err(|e| format!("{}: {e}", path.display()))
}
fn source_hash(dir: &Path) -> Result<String, String> {
    let mut names = vec![PathBuf::from("Cargo.toml"), PathBuf::from("Cargo.lock")];
    let entries = fs::read_dir(dir.join("src")).map_err(|e| e.to_string())?;
    for item in entries {
        let item = item.map_err(|e| e.to_string())?;
        if item.path().extension().and_then(|s| s.to_str()) == Some("rs") {
            names.push(PathBuf::from("src").join(item.file_name()));
        }
    }
    names.sort();
    check(
        names.iter().any(|p| p == Path::new("src/main.rs")),
        format!("{}: missing main.rs", dir.display()),
    )?;
    let mut hasher = Sha256::new();
    for name in names {
        let bytes =
            fs::read(dir.join(&name)).map_err(|e| format!("{}: {e}", dir.join(&name).display()))?;
        hasher.update(name.to_string_lossy().as_bytes());
        hasher.update([0]);
        hasher.update(bytes);
        hasher.update([0]);
    }
    Ok(format!("{:x}", hasher.finalize()))
}
fn git(repo: &Path, args: &[&str]) -> Result<String, String> {
    let output = Command::new("git")
        .args(args)
        .current_dir(repo)
        .output()
        .map_err(|e| format!("git {}: {e}", args.join(" ")))?;
    check(
        output.status.success(),
        format!(
            "git {}: {}",
            args.join(" "),
            String::from_utf8_lossy(&output.stderr).trim()
        ),
    )?;
    Ok(String::from_utf8_lossy(&output.stdout).trim().to_string())
}
fn frozen_head(study: &Path) -> Result<String, String> {
    let repo = study
        .parent()
        .and_then(Path::parent)
        .ok_or("study directory must be research/<name> within a Git repo")?;
    let tracked = [
        "PROTOCOL.md",
        "producer/Cargo.toml",
        "producer/Cargo.lock",
        "producer/src/main.rs",
        "verifier/Cargo.toml",
        "verifier/Cargo.lock",
        "verifier/src/main.rs",
        "runner/Cargo.toml",
        "runner/Cargo.lock",
        "runner/src/main.rs",
    ];
    for path in tracked {
        check(
            !git(study, &["ls-files", "--", path])?.is_empty(),
            format!("untracked scientific source: {path}"),
        )?;
    }
    check(
        git(
            study,
            &[
                "status",
                "--porcelain",
                "--untracked-files=all",
                "--",
                "PROTOCOL.md",
                "producer",
                "verifier",
                "runner",
            ],
        )?
        .is_empty(),
        "scientific source has uncommitted changes",
    )?;
    git(repo, &["rev-parse", "HEAD"])
}
fn call_prefix(base: &Path, name: &str) -> PathBuf {
    base.join(name)
}
fn suffix(prefix: &Path, ext: &str) -> PathBuf {
    PathBuf::from(format!("{}.{ext}", prefix.display()))
}
fn time_ns(t: libc::timeval) -> u64 {
    (t.tv_sec as u64)
        .saturating_mul(1_000_000_000)
        .saturating_add((t.tv_usec as u64).saturating_mul(1000))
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
fn external(command: &[String], prefix: &Path) -> Result<Value, String> {
    check(!command.is_empty(), "empty child command")?;
    let stdout_path = suffix(prefix, "stdout");
    let stderr_path = suffix(prefix, "stderr");
    let stdout = File::create(&stdout_path).map_err(|e| e.to_string())?;
    let stderr = File::create(&stderr_path).map_err(|e| e.to_string())?;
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
            let limit = libc::rlimit {
                rlim_cur: AS_BYTES,
                rlim_max: AS_BYTES,
            };
            if libc::setrlimit(libc::RLIMIT_AS, &limit) == -1 {
                return Err(std::io::Error::last_os_error());
            }
            Ok(())
        });
    }
    let start = Instant::now();
    let mut timed_out = false;
    let mut error: Option<String> = None;
    let mut returncode: Option<i32> = None;
    let mut usage: Option<libc::rusage> = None;
    match process.spawn() {
        Ok(child) => {
            let pid = child.id() as libc::pid_t;
            loop {
                let mut raw_status = 0;
                let mut child_usage: libc::rusage = unsafe { std::mem::zeroed() };
                let value =
                    unsafe { libc::wait4(pid, &mut raw_status, libc::WNOHANG, &mut child_usage) };
                if value == pid {
                    returncode = status_code(raw_status);
                    usage = Some(child_usage);
                    break;
                }
                if value == -1 {
                    error = Some(format!("wait4: {}", std::io::Error::last_os_error()));
                    unsafe { libc::kill(-pid, libc::SIGKILL) };
                    break;
                }
                if start.elapsed() >= Duration::from_secs(WALL_SECONDS) {
                    timed_out = true;
                    unsafe { libc::kill(-pid, libc::SIGKILL) };
                    if unsafe { libc::wait4(pid, &mut raw_status, 0, &mut child_usage) } == pid {
                        returncode = status_code(raw_status);
                        usage = Some(child_usage);
                    } else {
                        error = Some(format!(
                            "wait4 after timeout: {}",
                            std::io::Error::last_os_error()
                        ));
                    }
                    break;
                }
                thread::sleep(Duration::from_millis(5));
            }
        }
        Err(e) => {
            error = Some(format!("spawn: {e}"));
            fs::write(&stderr_path, format!("spawn: {e}\n")).map_err(|e| e.to_string())?;
        }
    }
    let receipt = json!({
        "schema":"m61-m8-coordinate-filter-child-call/v1", "command":command,
        "rlimit_as_bytes":AS_BYTES,"wall_limit_seconds":WALL_SECONDS,
        "thread_env":{"RAYON_NUM_THREADS":"1","OMP_NUM_THREADS":"1"},
        "wall_ns":start.elapsed().as_nanos().min(u64::MAX as u128) as u64,
        "timed_out":timed_out,"returncode":returncode,"error":error,
        "user_cpu_ns":usage.as_ref().map(|u|time_ns(u.ru_utime)),
        "system_cpu_ns":usage.as_ref().map(|u|time_ns(u.ru_stime)),
        "peak_rss_kib":usage.as_ref().map(|u|u.ru_maxrss.max(0) as u64),
        "stdout_sha256":sha(&stdout_path)?,"stderr_sha256":sha(&stderr_path)?,
    });
    write_new(&suffix(prefix, "call.json"), &receipt, 0o444)?;
    Ok(receipt)
}
fn success(call: &Value) -> bool {
    call["returncode"] == 0 && call["timed_out"] == false && call["error"].is_null()
}
fn json_line(path: &Path) -> Result<Value, String> {
    let text = fs::read_to_string(path).map_err(|e| e.to_string())?;
    check(
        !text.trim().is_empty() && !text.trim().contains('\n'),
        format!("{}: expected one JSON line", path.display()),
    )?;
    let value: Value = serde_json::from_str(text.trim()).map_err(|e| e.to_string())?;
    check(value.is_object(), "JSON object required")?;
    Ok(value)
}
fn executable(path: &Path) -> Result<PathBuf, String> {
    let canonical = fs::canonicalize(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mode = fs::metadata(&canonical)
        .map_err(|e| e.to_string())?
        .permissions()
        .mode();
    check(
        mode & 0o111 != 0,
        format!("not executable: {}", canonical.display()),
    )?;
    Ok(canonical)
}
fn run(args: &[String]) -> Result<(), String> {
    if args.len() != 5 {
        return Err(
            "usage: runner run PRODUCER VERIFIER CENSUS_JSON NEW_OUTPUT_DIR SOURCE_DIR".into(),
        );
    }
    let producer = executable(Path::new(&args[0]))?;
    let verifier = executable(Path::new(&args[1]))?;
    let input = fs::canonicalize(&args[2]).map_err(|e| format!("input: {e}"))?;
    check(
        sha(&input)? == INPUT_SHA256,
        "census JSON differs from pinned m8 receipt",
    )?;
    let study = fs::canonicalize(&args[4]).map_err(|e| format!("source dir: {e}"))?;
    let head = frozen_head(&study)?;
    let output = PathBuf::from(&args[3]);
    check(
        !output.exists(),
        format!("refuse existing output directory: {}", output.display()),
    )?;
    fs::create_dir(&output).map_err(|e| format!("{}: {e}", output.display()))?;
    let output = fs::canonicalize(output).map_err(|e| e.to_string())?;
    fs::create_dir(output.join("custody")).map_err(|e| e.to_string())?;
    fs::create_dir(output.join("calls")).map_err(|e| e.to_string())?;
    fs::create_dir(output.join("qualifier")).map_err(|e| e.to_string())?;

    let protocol_hash = sha(&study.join("PROTOCOL.md"))?;
    let source_hashes = json!({
        "producer":source_hash(&study.join("producer"))?,
        "verifier":source_hash(&study.join("verifier"))?,
        "runner":source_hash(&study.join("runner"))?,
    });
    let producer_hash = sha(&producer)?;
    let verifier_hash = sha(&verifier)?;
    let build_path = output.join("custody/build_manifest.json");
    write_new(
        &build_path,
        &json!({
            "schema":"m61-m8-coordinate-filter-build/v1", "phase":"build",
            "recorded_utc":utc_stamp(),"source_head":head,
            "protocol_sha256":protocol_hash,"crate_source_sha256":source_hashes,
            "producer_binary_path":producer,"producer_binary_sha256":producer_hash,
            "verifier_binary_path":verifier,"verifier_binary_sha256":verifier_hash,
            "input_path":input,"input_sha256":INPUT_SHA256,
        }),
        0o444,
    )?;
    let build_hash = sha(&build_path)?;
    let qualifier = output.join("qualifier/verifier");
    fs::copy(&verifier, &qualifier).map_err(|e| e.to_string())?;
    fs::set_permissions(&qualifier, fs::Permissions::from_mode(0o555))
        .map_err(|e| e.to_string())?;
    check(
        sha(&qualifier)? == verifier_hash,
        "qualifier byte copy mismatch",
    )?;
    let pre_path = output.join("custody/pre_call_manifest.json");
    write_new(
        &pre_path,
        &json!({
            "schema":"m61-m8-coordinate-filter-pre-call/v1", "phase":"pre_call",
            "recorded_utc":utc_stamp(),"source_head":head,
            "build_manifest_sha256":build_hash,"qualifier_path":qualifier,
            "qualifier_sha256":verifier_hash,"qualifier_mode":"0555",
            "producer_binary_sha256":producer_hash,"verifier_binary_sha256":verifier_hash,
            "input_sha256":INPUT_SHA256,"rlimit_as_bytes":AS_BYTES,
            "wall_limit_seconds_per_child":WALL_SECONDS,
            "maximum_partitions":18,"maximum_setup_middle_join_tests":14976,
            "maximum_target_middle_join_tests":4608,
        }),
        0o444,
    )?;
    let pre_hash = sha(&pre_path)?;
    let mut calls = Vec::new();
    let mut reason = None;

    let qualifier_prefix = call_prefix(&output.join("calls"), "qualifier_self_check");
    let qualifier_call = external(
        &[qualifier.display().to_string(), "--self-check".into()],
        &qualifier_prefix,
    )?;
    if !success(&qualifier_call) {
        reason = Some("qualifier_self_check_failed".to_string());
    }
    calls.push(json!({"name":"qualifier_self_check","call":qualifier_call}));
    let producer_self_prefix = call_prefix(&output.join("calls"), "producer_self_check");
    if reason.is_none() {
        let producer_self_call = external(
            &[producer.display().to_string(), "--self-check".into()],
            &producer_self_prefix,
        )?;
        if !success(&producer_self_call) {
            reason = Some("producer_self_check_failed".to_string());
        }
        calls.push(json!({"name":"producer_self_check","call":producer_self_call}));
    }
    let producer_prefix = call_prefix(&output.join("calls"), "producer");
    if reason.is_none() {
        check(
            sha(&producer)? == producer_hash && sha(&input)? == INPUT_SHA256,
            "producer or input changed before call",
        )?;
        let producer_call = external(
            &[producer.display().to_string(), input.display().to_string()],
            &producer_prefix,
        )?;
        if !success(&producer_call) {
            reason = Some("producer_failed_or_censored".to_string());
        } else if json_line(&suffix(&producer_prefix, "stdout")).is_err() {
            reason = Some("producer_stdout_not_single_json".to_string());
        }
        calls.push(json!({"name":"producer","call":producer_call}));
    }
    let verifier_prefix = call_prefix(&output.join("calls"), "verifier");
    if reason.is_none() {
        check(
            sha(&qualifier)? == verifier_hash && sha(&input)? == INPUT_SHA256,
            "qualifier or input changed before call",
        )?;
        let verifier_call = external(
            &[
                qualifier.display().to_string(),
                suffix(&producer_prefix, "stdout").display().to_string(),
                input.display().to_string(),
            ],
            &verifier_prefix,
        )?;
        if !success(&verifier_call) {
            reason = Some("independent_verifier_failed_or_censored".to_string());
        } else if !json_line(&suffix(&verifier_prefix, "stdout")).is_ok_and(|v| v["passed"] == true)
        {
            reason = Some("independent_verifier_did_not_pass".to_string());
        }
        calls.push(json!({"name":"verifier","call":verifier_call}));
    }
    let mutated_path = output.join("calls/mutated_receipt.json");
    let mutation_prefix = call_prefix(&output.join("calls"), "mutation_copy");
    if reason.is_none() {
        let mutation_call = external(
            &[
                qualifier.display().to_string(),
                "--mutation-copy".into(),
                suffix(&producer_prefix, "stdout").display().to_string(),
                mutated_path.display().to_string(),
            ],
            &mutation_prefix,
        )?;
        if !success(&mutation_call)
            || !mutated_path.is_file()
            || !json_line(&suffix(&mutation_prefix, "stdout"))
                .is_ok_and(|v| v["changed_fields"] == 1 && v["row_id_mutation"] == true)
        {
            reason = Some("row_mutation_unavailable_or_failed".to_string());
        } else if sha(&mutated_path)? == sha(&suffix(&producer_prefix, "stdout"))? {
            reason = Some("row_mutation_identical_to_original".to_string());
        }
        calls.push(json!({"name":"mutation_copy","call":mutation_call}));
    }
    let refusal_prefix = call_prefix(&output.join("calls"), "mutation_refusal");
    if reason.is_none() {
        let refusal_call = external(
            &[
                qualifier.display().to_string(),
                mutated_path.display().to_string(),
                input.display().to_string(),
            ],
            &refusal_prefix,
        )?;
        let stderr =
            fs::read_to_string(suffix(&refusal_prefix, "stderr")).map_err(|e| e.to_string())?;
        if refusal_call["returncode"] != 1
            || refusal_call["timed_out"] != false
            || !refusal_call["error"].is_null()
            || !stderr.contains("VERIFIER_ERROR")
        {
            reason = Some("mutated_row_not_cleanly_refused".to_string());
        }
        calls.push(json!({"name":"mutation_refusal","call":refusal_call}));
    }
    let post_path = output.join("custody/post_call_manifest.json");
    let after_hashes = json!({
        "protocol":sha(&study.join("PROTOCOL.md"))?,
        "producer_source":source_hash(&study.join("producer"))?,
        "verifier_source":source_hash(&study.join("verifier"))?,
        "runner_source":source_hash(&study.join("runner"))?,
        "producer_binary":sha(&producer)?,"verifier_binary":sha(&verifier)?,
        "qualifier":sha(&qualifier)?,"input":sha(&input)?,
    });
    let custody_valid = after_hashes["protocol"] == protocol_hash
        && after_hashes["producer_source"] == source_hashes["producer"]
        && after_hashes["verifier_source"] == source_hashes["verifier"]
        && after_hashes["runner_source"] == source_hashes["runner"]
        && after_hashes["producer_binary"] == producer_hash
        && after_hashes["verifier_binary"] == verifier_hash
        && after_hashes["qualifier"] == verifier_hash
        && after_hashes["input"] == INPUT_SHA256;
    if !custody_valid && reason.is_none() {
        reason = Some("post_call_custody_mismatch".into());
    }
    write_new(
        &post_path,
        &json!({
            "schema":"m61-m8-coordinate-filter-post-call/v1", "phase":"post_call",
            "recorded_utc":utc_stamp(),"source_head":head,
            "build_manifest_sha256":build_hash,"pre_call_manifest_sha256":pre_hash,
            "after_sha256":after_hashes,"custody_valid":custody_valid,
            "call_receipts":calls.iter().map(|c|c["call"].clone()).collect::<Vec<_>>(),
        }),
        0o444,
    )?;
    let post_hash = sha(&post_path)?;
    let status = if reason.is_none() {
        "verified_complete"
    } else {
        "censored_or_failed"
    };
    let summary = json!({
        "schema":"m61-m8-coordinate-filter-panel/v1", "status":status,
        "reason":reason,"source_head":head,"input_sha256":INPUT_SHA256,
        "source_sha256":source_hashes,"producer_binary_sha256":producer_hash,
        "verifier_binary_sha256":verifier_hash,"qualifier_sha256":verifier_hash,
        "build_manifest_sha256":build_hash,"pre_call_manifest_sha256":pre_hash,
        "post_call_manifest_sha256":post_hash,"custody_valid":custody_valid,
        "calls":calls,
        "producer_stdout_sha256":if suffix(&producer_prefix,"stdout").exists() {
            Some(sha(&suffix(&producer_prefix,"stdout"))?) } else { None },
        "verifier_stdout_sha256":if suffix(&verifier_prefix,"stdout").exists() {
            Some(sha(&suffix(&verifier_prefix,"stdout"))?) } else { None },
        "mutation_receipt_sha256":if mutated_path.exists() {
            Some(sha(&mutated_path)?) } else { None },
        "mutation_refusal_stderr_sha256":if suffix(&refusal_prefix,"stderr").exists() {
            Some(sha(&suffix(&refusal_prefix,"stderr"))?) } else { None },
    });
    write_new(&output.join("panel_summary.json"), &summary, 0o444)?;
    println!("{summary}");
    check(
        status == "verified_complete",
        format!("panel {status}: {}", summary["reason"]),
    )
}
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let result = match args.split_first() {
        Some((command, rest)) if command == "run" => run(rest),
        _ => {
            Err("usage: runner run PRODUCER VERIFIER CENSUS_JSON NEW_OUTPUT_DIR SOURCE_DIR".into())
        }
    };
    if let Err(error) = result {
        eprintln!("COORDINATE_FILTER_RUNNER_ERROR {error}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fresh_dir(label: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!(
            "m8-filter-runner-{label}-{}-{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap()
                .as_nanos(),
        ));
        fs::create_dir(&dir).unwrap();
        dir
    }

    #[test]
    fn pre_call_manifest_cannot_be_replaced() {
        let dir = fresh_dir("immutability");
        let file = dir.join("pre_call_manifest.json");
        write_new(&file, &json!({"phase":"pre_call"}), 0o444).unwrap();
        assert!(write_new(&file, &json!({"phase":"replacement"}), 0o444).is_err());
        assert_eq!(
            serde_json::from_slice::<Value>(&fs::read(&file).unwrap()).unwrap()["phase"],
            "pre_call"
        );
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn child_receipt_preserves_nonzero_exit_and_output_hash() {
        let dir = fresh_dir("failure");
        let receipt = external(
            &[
                "/bin/sh".into(),
                "-c".into(),
                "printf 'native-refusal'; exit 7".into(),
            ],
            &dir.join("child"),
        )
        .unwrap();
        assert_eq!(receipt["returncode"], 7);
        assert_eq!(receipt["timed_out"], false);
        assert!(!success(&receipt));
        assert_eq!(
            receipt["stdout_sha256"],
            sha(&dir.join("child.stdout")).unwrap()
        );
        fs::remove_dir_all(dir).unwrap();
    }
}

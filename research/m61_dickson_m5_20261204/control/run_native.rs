//! Native capped launcher for the source-frozen eight-cell m5 section panel.
//! This orchestrates native producer and independent native verifier binaries.
//! It never solves a coordinate query or treats supplied sections as one.
//!
//! cargo run --release --locked --offline --manifest-path control/Cargo.toml -- \
//!   PRODUCER VERIFIER NEW_OUTPUT_DIR

use serde_json::{json, Map, Value};
use sha2::{Digest, Sha256};
use std::env;
use std::fs::{self, File, OpenOptions};
use std::io::{self, Write};
use std::os::unix::fs::PermissionsExt;
use std::os::unix::process::CommandExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::thread;
use std::time::{Duration, Instant};
use std::time::{SystemTime, UNIX_EPOCH};

const AS_LIMIT: u64 = 2 * 1024 * 1024 * 1024;
const CASES: [&str; 8] = [
    "p8191_b8_pos",
    "p8191_b8_miss",
    "p8191_b16_pos",
    "p8191_b16_miss",
    "p131071_b16_pos",
    "p131071_b16_miss",
    "p131071_b32_pos",
    "p131071_b32_miss",
];
const HEADER: &str = "schema\tid\tp\tB\tr\ts\tverdict\tL\ttruth_count\ttuples_checked\torder\tseed_a\tseed_trials\troot_add\troot_mul\troot_inv\ttruth_add\ttruth_mul\ttruth_inv\ttruth_group_calls\tsection_add\tsection_mul\tsection_inv\tquotient_add\tquotient_mul\tquotient_inv\tb\tc\td\tu\tv\tq0\tq1\tq2\tq3\tq4\tq5\tleaves";
const SOURCES: [&str; 6] = [
    "research/m61_dickson_m5_20261204/PROTOCOL.md",
    "research/m61_dickson_m5_20261204/control/Cargo.toml",
    "research/m61_dickson_m5_20261204/control/Cargo.lock",
    "research/m61_dickson_m5_20261204/control/run_native.rs",
    "research/m61_dickson_m5_20261204/control/producer.rs",
    "research/m61_dickson_m5_20261204/control/verifier.rs",
];

fn sha(path: &Path) -> io::Result<String> {
    let bytes = fs::read(path)?;
    Ok(format!("{:x}", Sha256::digest(bytes)))
}
fn write_new_json(path: &Path, value: &Value) -> Result<(), Box<dyn std::error::Error>> {
    let mut file = OpenOptions::new().write(true).create_new(true).open(path)?;
    serde_json::to_writer_pretty(&mut file, value)?;
    writeln!(file)?;
    Ok(())
}
fn git(repo: &Path, args: &[&str]) -> Result<String, Box<dyn std::error::Error>> {
    let output = Command::new("git")
        .arg("-C")
        .arg(repo)
        .args(args)
        .output()?;
    if !output.status.success() {
        return Err(format!(
            "git {} failed: {}",
            args.join(" "),
            String::from_utf8_lossy(&output.stderr)
        )
        .into());
    }
    Ok(String::from_utf8(output.stdout)?.trim().to_owned())
}
fn source_freeze(repo: &Path) -> Result<(String, Value), Box<dyn std::error::Error>> {
    let mut hashes = Map::new();
    for rel in SOURCES {
        git(repo, &["ls-files", "--error-unmatch", "--", rel])?;
        if !git(repo, &["status", "--porcelain", "--", rel])?.is_empty() {
            return Err(format!("source is dirty: {rel}").into());
        }
        hashes.insert(rel.to_owned(), Value::String(sha(&repo.join(rel))?));
    }
    Ok((git(repo, &["rev-parse", "HEAD"])?, Value::Object(hashes)))
}
fn tool_version(program: &str) -> Option<String> {
    let output = Command::new(program).arg("--version").output().ok()?;
    if !output.status.success() {
        return None;
    }
    String::from_utf8(output.stdout)
        .ok()
        .map(|s| s.trim().to_owned())
}
fn file_hashes(dir: &Path) -> Result<Value, Box<dyn std::error::Error>> {
    fn visit(
        base: &Path,
        current: &Path,
        files: &mut Map<String, Value>,
    ) -> Result<(), Box<dyn std::error::Error>> {
        let mut entries: Vec<_> = fs::read_dir(current)?.collect::<Result<_, _>>()?;
        entries.sort_by_key(|entry| entry.path());
        for entry in entries {
            let path = entry.path();
            if path.is_dir() {
                visit(base, &path, files)?
            } else if path.is_file() {
                let name = path
                    .strip_prefix(base)?
                    .to_str()
                    .ok_or("non-UTF8 evidence path")?;
                files.insert(
                    name.to_owned(),
                    json!({"sha256":sha(&path)?,"bytes":fs::metadata(&path)?.len()}),
                );
            } else {
                return Err(format!("unexpected evidence type: {}", path.display()).into());
            }
        }
        Ok(())
    }
    let mut files = Map::new();
    visit(dir, dir, &mut files)?;
    Ok(Value::Object(files))
}
fn absolute_existing(path: &str) -> Result<PathBuf, Box<dyn std::error::Error>> {
    let path = fs::canonicalize(path)?;
    if !path.is_file() {
        return Err(format!("not a file: {}", path.display()).into());
    }
    Ok(path)
}
fn immutable_qualifier(verifier: &Path) -> Result<PathBuf, Box<dyn std::error::Error>> {
    let stamp = SystemTime::now().duration_since(UNIX_EPOCH)?.as_nanos();
    let copy = env::temp_dir().join(format!("m5-qualifier-{}-{stamp}", std::process::id()));
    let mut target = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&copy)?;
    let mut original = File::open(verifier)?;
    io::copy(&mut original, &mut target)?;
    target.flush()?;
    drop(target);
    fs::set_permissions(&copy, fs::Permissions::from_mode(0o500))?;
    if sha(&copy)? != sha(verifier)? {
        return Err("immutable qualifier copy differs from verifier binary".into());
    }
    Ok(copy)
}
fn new_output(path: &str) -> Result<PathBuf, Box<dyn std::error::Error>> {
    let requested = Path::new(path);
    if requested.exists() {
        return Err("output directory must not exist".into());
    }
    let parent = requested
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let parent = fs::canonicalize(parent)?;
    let leaf = requested
        .file_name()
        .ok_or("output directory needs a leaf name")?;
    Ok(parent.join(leaf))
}
fn time_ns(tv: libc::timeval) -> u64 {
    (tv.tv_sec as u64)
        .saturating_mul(1_000_000_000)
        .saturating_add((tv.tv_usec as u64).saturating_mul(1_000))
}
fn call(
    program: &Path,
    args: &[&str],
    prefix: &Path,
    deadline: u64,
) -> Result<Value, Box<dyn std::error::Error>> {
    let binary_hash = sha(program)?;
    let stdout = prefix.with_extension("stdout");
    let stderr = prefix.with_extension("stderr");
    let call_path = prefix.with_extension("call.json");
    // The output directory is create-new, and every call prefix is unique.
    // create_new also refuses any accidental prefix reuse within this run.
    let out = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&stdout)?;
    let err = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&stderr)?;
    let started = Instant::now();
    let mut command = Command::new(program);
    command
        .args(args)
        .stdout(Stdio::from(out))
        .stderr(Stdio::from(err))
        .env("RAYON_NUM_THREADS", "1")
        .env("OMP_NUM_THREADS", "1");
    unsafe {
        command.pre_exec(|| {
            if libc::setsid() == -1 {
                return Err(io::Error::last_os_error());
            }
            let limit = libc::rlimit {
                rlim_cur: AS_LIMIT,
                rlim_max: AS_LIMIT,
            };
            if libc::setrlimit(libc::RLIMIT_AS, &limit) == -1 {
                return Err(io::Error::last_os_error());
            }
            Ok(())
        });
    }
    let mut error: Option<String> = None;
    let mut code: Option<i32> = None;
    let mut usage: Option<libc::rusage> = None;
    let mut timed_out = false;
    match command.spawn() {
        Ok(child) => {
            let pid = child.id() as libc::pid_t;
            loop {
                let mut status = 0;
                let mut observed: libc::rusage = unsafe { std::mem::zeroed() };
                let result = unsafe { libc::wait4(pid, &mut status, libc::WNOHANG, &mut observed) };
                if result == pid {
                    code = if libc::WIFEXITED(status) {
                        Some(libc::WEXITSTATUS(status))
                    } else if libc::WIFSIGNALED(status) {
                        Some(-libc::WTERMSIG(status))
                    } else {
                        None
                    };
                    usage = Some(observed);
                    break;
                }
                if result == -1 {
                    let problem = io::Error::last_os_error();
                    if problem.kind() == io::ErrorKind::Interrupted {
                        continue;
                    }
                    error = Some(format!("wait4 failed: {problem}"));
                    unsafe { libc::kill(-pid, libc::SIGKILL) };
                    let done = unsafe { libc::wait4(pid, &mut status, 0, &mut observed) };
                    if done == pid {
                        usage = Some(observed)
                    }
                    break;
                }
                if started.elapsed() >= Duration::from_secs(deadline) {
                    timed_out = true;
                    unsafe { libc::kill(-pid, libc::SIGKILL) };
                    let done = unsafe { libc::wait4(pid, &mut status, 0, &mut observed) };
                    if done == pid {
                        code = if libc::WIFEXITED(status) {
                            Some(libc::WEXITSTATUS(status))
                        } else if libc::WIFSIGNALED(status) {
                            Some(-libc::WTERMSIG(status))
                        } else {
                            None
                        };
                        usage = Some(observed);
                    } else {
                        error = Some(format!("wait4 after timeout returned {done}"))
                    }
                    break;
                }
                thread::sleep(Duration::from_millis(20));
            }
            drop(child);
        }
        Err(problem) => error = Some(format!("spawn failed: {problem}")),
    }
    let command_line: Vec<String> = std::iter::once(program.display().to_string())
        .chain(args.iter().map(|s| (*s).to_owned()))
        .collect();
    let result = json!({
        "schema":"m5-section-native-call/v1","command":command_line,
        "binary_sha256":binary_hash,
        "deadline_seconds":deadline,"rlimit_as_bytes":AS_LIMIT,
        "thread_env":{"RAYON_NUM_THREADS":"1","OMP_NUM_THREADS":"1"},
        "wall_ns":started.elapsed().as_nanos().min(u64::MAX as u128) as u64,
        "timed_out":timed_out,"returncode":code,"error":error,
        "user_cpu_ns":usage.map(|u|time_ns(u.ru_utime)),
        "system_cpu_ns":usage.map(|u|time_ns(u.ru_stime)),
        "peak_rss_kib":usage.map(|u|u.ru_maxrss),
        "stdout_sha256":sha(&stdout)?,"stderr_sha256":sha(&stderr)?,
    });
    write_new_json(&call_path, &result)?;
    Ok(result)
}
fn succeeded(call: &Value) -> bool {
    call["returncode"].as_i64() == Some(0)
        && call["timed_out"].as_bool() == Some(false)
        && call["error"].is_null()
}
fn valid_tsv(path: &Path, case: &str) -> bool {
    let Ok(data) = fs::read_to_string(path) else {
        return false;
    };
    let lines: Vec<&str> = data.lines().collect();
    if lines.len() != 2 || lines[0] != HEADER {
        return false;
    }
    let row: Vec<&str> = lines[1].split('\t').collect();
    row.len() == 38 && row[0] == "m5-section/v1" && row[1] == case
}
fn mutation(source: &Path, output: &Path, name: &str) -> Result<(), Box<dyn std::error::Error>> {
    let data = fs::read_to_string(source)?;
    let lines: Vec<&str> = data.lines().collect();
    if lines.len() != 2 {
        return Err("mutation source is not a two-row TSV".into());
    }
    let mut row: Vec<String> = lines[1].split('\t').map(str::to_owned).collect();
    if row.len() != 38 {
        return Err("mutation source field count differs".into());
    }
    let p: u64 = row[2].parse()?;
    match name {
        "target_x" => row[4] = ((row[4].parse::<u64>()? + 1) % p).to_string(),
        "verdict" => row[6] = "absent".into(),
        "section_b" => row[26] = ((row[26].parse::<u64>()? + 1) % p).to_string(),
        "quintic_q0" => row[31] = ((row[31].parse::<u64>()? + 1) % p).to_string(),
        "witness_x" => {
            let mut leaves: Vec<String> = row[37].split(',').map(str::to_owned).collect();
            let (x, y) = leaves[0].split_once(':').ok_or("malformed first leaf")?;
            leaves[0] = format!("{}:{y}", (x.parse::<u64>()? + 1) % p);
            row[37] = leaves.join(",");
        }
        _ => return Err("unknown mutation".into()),
    }
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)?;
    writeln!(file, "{}\n{}", lines[0], row.join("\t"))?;
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = env::args().collect();
    if args.len() != 4 {
        return Err("usage: run_native PRODUCER VERIFIER NEW_OUTPUT_DIR".into());
    }
    let producer = absolute_existing(&args[1])?;
    let verifier = absolute_existing(&args[2])?;
    let output = new_output(&args[3])?;
    let control = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let repo = control
        .ancestors()
        .nth(3)
        .ok_or("cannot locate repo root")?;
    let (head, sources) = source_freeze(repo)?;
    let self_binary = env::current_exe()?;
    fs::create_dir(&output)?;
    let checks = output.join("checks");
    fs::create_dir(&checks)?;
    let build_path = output.join("build_manifest.json");
    let build = json!({
        "schema":"m5-section-native-build/v1","source_head":head,
        "source_sha256":sources,"rustc_version":tool_version("rustc"),
        "cargo_version":tool_version("cargo"),
        "producer_build_recipe":"rustc -O -D warnings control/producer.rs",
        "verifier_build_recipe":"rustc -O -D warnings control/verifier.rs",
        "runner_build_recipe":"cargo build --release --locked --offline --manifest-path control/Cargo.toml",
        "recipe_note":"Recipes describe reproduction; exact compiled files are pinned by the following SHA-256 digests, not inferred from a recipe string.",
        "producer_sha256":sha(&producer)?,"verifier_sha256":sha(&verifier)?,
        "runner_sha256":sha(&self_binary)?,
    });
    write_new_json(&build_path, &build)?;
    let qualifier = immutable_qualifier(&verifier)?;
    let qualifier_hash = sha(&qualifier)?;
    let pre = json!({
        "schema":"m5-section-native-pre-call/v1","source_head":head,
        "build_manifest_sha256":sha(&build_path)?,
        "source_sha256":sources,"producer_sha256":sha(&producer)?,
        "verifier_sha256":sha(&verifier)?,"immutable_qualifier_sha256":qualifier_hash,
        "runner_sha256":sha(&self_binary)?,
        "producer":producer,"verifier_source_binary":verifier,
        "immutable_qualifier":qualifier,"runner":self_binary,
        "cases":CASES,"rlimit_as_bytes":AS_LIMIT,
        "wall_cap_b8_b16_seconds":120,"wall_cap_b32_seconds":180,
        "thread_env":{"RAYON_NUM_THREADS":"1","OMP_NUM_THREADS":"1"},
        "note":"Native supplied-section truth and geometry controls only; no coordinate-input search or O(B) claim."
    });
    let pre_path = output.join("pre_call_manifest.json");
    write_new_json(&pre_path, &pre)?;
    let mut rows = Vec::new();
    for (program, name) in [
        (&producer, "producer_controls"),
        (&qualifier, "verifier_controls"),
    ] {
        let result = call(program, &["--controls"], &checks.join(name), 600)?;
        rows.push(json!({"id":name,"complete":succeeded(&result),"call":result}));
    }
    for case in CASES {
        let deadline = if case.contains("b32") { 180 } else { 120 };
        let result = call(&producer, &["--case", case], &output.join(case), deadline)?;
        let tsv = output.join(format!("{case}.tsv"));
        fs::copy(output.join(format!("{case}.stdout")), &tsv)?;
        let parsed = succeeded(&result) && valid_tsv(&tsv, case);
        let verifier_call = if parsed {
            Some(call(
                &qualifier,
                &["--file", tsv.to_str().ok_or("non-UTF8 TSV path")?],
                &checks.join(format!("verify_{case}")),
                600,
            )?)
        } else {
            None
        };
        let verified = verifier_call.as_ref().is_some_and(succeeded);
        rows.push(json!({"id":case,"complete":parsed&&verified,
            "producer_call":result,"tsv_sha256":sha(&tsv)?,
            "verifier_complete":verified,"verifier_call":verifier_call}));
    }
    let source = output.join("p8191_b8_pos.tsv");
    let mut mutations = Vec::new();
    if valid_tsv(&source, "p8191_b8_pos") {
        for name in [
            "target_x",
            "verdict",
            "section_b",
            "quintic_q0",
            "witness_x",
        ] {
            let bad = output.join(format!("mutation_{name}.tsv"));
            mutation(&source, &bad, name)?;
            let result = call(
                &qualifier,
                &["--file", bad.to_str().ok_or("non-UTF8 mutation path")?],
                &checks.join(format!("mutation_{name}")),
                600,
            )?;
            let reason = match name {
                "target_x" => "target x differs from frozen fixture",
                "verdict" => "verdict differs from frozen fixture",
                "section_b" | "quintic_q0" => {
                    "section or quintic differs from frozen expected geometry"
                }
                "witness_x" => "leaves differ from first five canonical base columns",
                _ => unreachable!(),
            };
            let stderr = fs::read_to_string(checks.join(format!("mutation_{name}.stderr")))?;
            let rejected = result["returncode"].as_i64() == Some(1)
                && result["timed_out"].as_bool() == Some(false)
                && result["error"].is_null()
                && stderr.contains(reason);
            mutations.push(json!({"name":name,"rejected":rejected,
                "expected_reason":reason,"call":result,"tsv_sha256":sha(&bad)?}));
        }
    }
    let all_complete = rows.len() == 10
        && rows
            .iter()
            .all(|row| row["complete"].as_bool() == Some(true))
        && mutations.len() == 5
        && mutations
            .iter()
            .all(|row| row["rejected"].as_bool() == Some(true));
    let post_path = output.join("post_call_manifest.json");
    let post = json!({
        "schema":"m5-section-native-post-call/v1",
        "source_head":head,
        "build_manifest_sha256":sha(&build_path)?,
        "pre_call_manifest_sha256":sha(&pre_path)?,
        "runner_sha256":sha(&self_binary)?,
        "immutable_qualifier_sha256":sha(&qualifier)?,
        "status":if all_complete {"verified"} else {"incomplete"},
        "raw_file_hashes":file_hashes(&output)?,
    });
    write_new_json(&post_path, &post)?;
    let result = json!({
        "schema":"m5-section-control-panel/v1","runner_lang":"rust",
        "build_manifest_sha256":sha(&build_path)?,
        "pre_call_manifest_sha256":sha(&pre_path)?,
        "post_call_manifest_sha256":sha(&post_path)?,
        "source_head":head,"source_sha256":sources,
        "producer_sha256":sha(&producer)?,"verifier_sha256":sha(&verifier)?,
        "immutable_qualifier_sha256":sha(&qualifier)?,"immutable_qualifier":qualifier,
        "runner_sha256":sha(&self_binary)?,
        "platform":{"os":env::consts::OS,"arch":env::consts::ARCH,
                    "logical_cpus":thread::available_parallelism().map(|n|n.get()).ok()},
        "cases":rows,"mutations":mutations,
        "status":if all_complete {"verified"} else {"incomplete"},
        "note":"Native supplied-section and exhaustive toy-truth controls only; no coordinate-input search verdict or O(B) claim."
    });
    write_new_json(&output.join("panel_summary.json"), &result)?;
    println!(
        "{} {} calls {} mutations",
        result["status"].as_str().unwrap_or("invalid"),
        rows.len(),
        mutations.len()
    );
    if all_complete {
        Ok(())
    } else {
        Err("native control panel incomplete".into())
    }
}

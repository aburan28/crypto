//! A distinct, preregistered whole-bitcode compiler context. No app timings.
//! Old native-only and manual Root3GiB supervisors remain unchanged.
use std::os::unix::ffi::OsStrExt;
use std::os::unix::process::CommandExt;
use std::{
    env, fs,
    io::Write,
    path::Path,
    process::{Command, Stdio},
    thread,
    time::Duration,
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
const CAP: u64 = 3600;
// Carried3197 includes the closed library trial; new bootstrap reserves40.
const CARRIED: u64 = 3237;
const PHYSICAL: u64 = 15032385536;
const TARGET: u64 = 1610612736;
const FREE: u64 = 1073741824;
unsafe extern "C" {
    fn kill(pid: i32, signal: i32) -> i32;
}

fn require(ok: bool, reason: &str) -> Result<()> {
    if ok { Ok(()) } else { Err(reason.into()) }
}
fn reserve(stage: &str) -> Result<u64> {
    match stage {
        "producer" | "checker" => Ok(40),
        "Root-app-control" => Ok(250),
        "Root-app-candidate" => Ok(110),
        "worker-control" | "worker-candidate" => Ok(70),
        _ => Err("unknown stage".into()),
    }
}
fn refuse(bytes: u64, memory: u64, persistent_free: u64, tmp_free: u64) -> bool {
    bytes > TARGET || memory > PHYSICAL || persistent_free < FREE || tmp_free < FREE
}
fn tree_bytes(path: &Path) -> Result<u64> {
    let mut size = 0u64;
    for entry in fs::read_dir(path)? {
        let entry = entry?;
        let meta = fs::symlink_metadata(entry.path())?;
        require(!meta.is_symlink(), "no symlink build outputs")?;
        size = size
            .checked_add(if meta.is_dir() {
                tree_bytes(&entry.path())?
            } else {
                meta.len()
            })
            .ok_or("output size overflow")?;
    }
    Ok(size)
}
fn resources(target: &Path) -> Result<(u64, u64, u64, u64)> {
    let bytes = tree_bytes(target)?;
    let memory = fs::read_to_string("/sys/fs/cgroup/memory.current")?
        .trim()
        .parse()?;
    let df = Command::new("df")
        .args(["-B1", "--output=avail", "/workspace", "/dev/shm"])
        .output()?;
    require(df.status.success(), "df failed")?;
    let text = String::from_utf8(df.stdout)?;
    let free: Vec<u64> = text
        .lines()
        .skip(1)
        .map(|s| s.trim().parse())
        .collect::<std::result::Result<_, _>>()?;
    require(free.len() == 2, "df roster")?;
    Ok((bytes, memory, free[0], free[1]))
}
fn allowed_root(command: &[&std::ffi::OsStr], stage: &str) -> bool {
    let words: Vec<_> = command.iter().map(|s| s.to_string_lossy()).collect();
    let crate_name = words
        .windows(2)
        .find_map(|s| {
            if s[0] == "--crate-name" {
                Some(s[1].as_ref())
            } else {
                None
            }
        })
        .or_else(|| words.iter().find_map(|s| s.strip_prefix("--crate-name=")));
    let root = crate_name == Some("crypto_lib");
    if !root {
        let expected = match stage {
            "producer" => "certified_relations",
            "checker" => "relation_replay_checker",
            "worker-control" => "root_bitcode_control",
            "worker-candidate" => "root_bitcode_candidate",
            _ => return false,
        };
        return crate_name == Some(expected);
    }
    if stage != "Root-app-control" && stage != "Root-app-candidate" {
        return false;
    }
    for flag in [
        "opt-level=0",
        "codegen-units=256",
        "lto=off",
        "llvm-args=-threads=1",
        "debug-assertions=off",
        "overflow-checks=off",
    ] {
        if !words.windows(2).any(|s| s[0] == "-C" && s[1] == flag) {
            return false;
        }
    }
    let plugin = words.iter().any(|s| s.as_ref() == "-Clinker-plugin-lto");
    let deferred = words
        .iter()
        .any(|s| s.as_ref() == "-Cno-prepopulate-passes");
    let source = if stage == "Root-app-control" {
        "/dev/shm/relation-root-bitcode-app-source-20261215-v1/src/full_root_qualification.rs"
    } else {
        "/dev/shm/relation-root-bitcode-app-candidate-source-20261215-v1/src/full_root_qualification.rs"
    };
    let binary = words
        .windows(2)
        .any(|s| s[0] == "--crate-type" && s[1] == "bin");
    let serial_link = words
        .iter()
        .any(|s| s.as_ref() == "-Clink-arg=-Wl,--threads=1,--thinlto-jobs=1,--lto-O3");
    plugin
        && deferred
        && binary
        && serial_link
        && words.iter().any(|s| s.as_ref() == source)
        && !words.iter().any(|s| s.as_ref() == "--test")
}
fn command_bounds(command: &[&std::ffi::OsStr], stage: &str) -> bool {
    let words: Vec<_> = command.iter().map(|s| s.to_string_lossy()).collect();
    let seconds = if stage == "Root-app-candidate" {
        "100"
    } else if stage.starts_with("Root-") {
        "240"
    } else if stage.starts_with("worker-") {
        "60"
    } else {
        "30"
    };
    let address = if stage.starts_with("Root-") {
        "--as=10737418240"
    } else {
        "--as=2147483648"
    };
    let file = if stage.starts_with("Root-") {
        "--fsize=1073741824"
    } else {
        "--fsize=134217728"
    };
    words.windows(4).any(|s| {
        s[0] == "timeout" && s[1] == "--signal=TERM" && s[2] == "--kill-after=10" && s[3] == seconds
    }) && words
        .windows(3)
        .any(|s| s[0] == "taskset" && s[1] == "-c" && s[2] == "0")
        && words.iter().any(|s| s.as_ref() == address)
        && words.iter().any(|s| s.as_ref() == file)
}
fn terminate(child: &mut std::process::Child) {
    if child.try_wait().ok().flatten().is_some() {
        return;
    }
    unsafe {
        kill(-(child.id() as i32), 15);
    }
    for _ in 0..100 {
        if child.try_wait().ok().flatten().is_some() {
            return;
        }
        thread::sleep(Duration::from_millis(100));
    }
    unsafe {
        kill(-(child.id() as i32), 9);
    }
    let _ = child.wait();
}
struct ChildGuard(std::process::Child);
impl Drop for ChildGuard {
    fn drop(&mut self) {
        terminate(&mut self.0);
    }
}
fn capture(pid: u32, out: &Path, budget: &mut usize) -> Result<()> {
    if *budget == 0 {
        return Ok(());
    }
    *budget -= 1;
    if let Ok(raw) = fs::read(format!("/proc/{pid}/cmdline")) {
        if raw.split(|b| *b == 0).next().is_some_and(|s| {
            Path::new(std::ffi::OsStr::from_bytes(s)).file_name()
                == Some(std::ffi::OsStr::new("rustc"))
        }) && !out.join("actual-compiler-argv.nul").exists()
        {
            fs::write(out.join("actual-compiler-argv.nul"), raw)?;
        }
    }
    for entry in fs::read_dir("/proc")?.take(8192) {
        let entry = entry?;
        let Some(id) = entry
            .file_name()
            .to_str()
            .and_then(|s| s.parse::<u32>().ok())
        else {
            continue;
        };
        if let Ok(status) = fs::read_to_string(entry.path().join("status")) {
            let parent = status
                .lines()
                .find_map(|s| s.strip_prefix("PPid:"))
                .and_then(|s| s.trim().parse::<u32>().ok());
            if parent == Some(pid) {
                capture(id, out, budget)?;
            }
        }
    }
    Ok(())
}
fn selftest() -> Result<()> {
    require(!refuse(TARGET, PHYSICAL, FREE, FREE), "boundary admitted")?;
    require(refuse(TARGET + 1, 0, FREE, FREE), "target refusal")?;
    require(refuse(0, PHYSICAL + 1, FREE, FREE), "physical refusal")?;
    require(refuse(0, 0, FREE - 1, FREE), "persistent refusal")?;
    require(refuse(0, 0, FREE, FREE - 1), "tmpfs refusal")?;
    require(reserve("unknown").is_err(), "unknown stage refusal")?;
    require(
        CARRIED + 250 + 110 == 3597 && 3597 < CAP,
        "original ledger bound",
    )?;
    let bad = [
        std::ffi::OsStr::new("rustc"),
        std::ffi::OsStr::new("--crate-name"),
        std::ffi::OsStr::new("crypto_lib"),
    ];
    require(
        !allowed_root(&bad, "Root-app-control"),
        "old/native Root context refused",
    )?;
    println!("8 resource/profile/budget checks pass; no child or Root spawned");
    Ok(())
}
fn main() -> Result<()> {
    let args: Vec<_> = env::args_os().collect();
    if args.len() == 2 && args[1] == "--selftest" {
        return selftest();
    }
    require(
        args.len() == 6,
        "usage: monitor target stage argv.nul source-and-command.sha256 budget-file",
    )?;
    let target = Path::new(&args[1]);
    let stage = args[2].to_str().ok_or("stage encoding")?;
    let charge = reserve(stage)?;
    let argv_file = Path::new(&args[3]);
    let guard = Path::new(&args[4]);
    let ledger = Path::new(&args[5]);
    require(
        ledger.parent() == Some(target),
        "ledger must belong to fresh target",
    )?;
    let raw = fs::read(argv_file)?;
    let command: Vec<_> = raw
        .split(|b| *b == 0)
        .filter(|b| !b.is_empty())
        .map(std::ffi::OsStr::from_bytes)
        .collect();
    require(
        !command.is_empty() && allowed_root(&command, stage) && command_bounds(&command, stage),
        "compiler context/profile/bounds not admitted",
    )?;
    if stage == "Root-app-candidate" {
        require(
            target.join("control-qualified.success").is_file(),
            "control qualification required before candidate",
        )?;
    }
    let out = target.join(format!("{stage}-monitor"));
    fs::create_dir(&out)?;
    let check = Command::new("sha256sum")
        .args([std::ffi::OsStr::new("-c"), guard.as_os_str()])
        .output()?;
    fs::write(out.join("input-precheck.stdout"), check.stdout)?;
    fs::write(out.join("input-precheck.stderr"), check.stderr)?;
    require(
        check.status.success(),
        "source/command/dependency guard refused before compiler",
    )?;
    if !ledger.exists() {
        fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(ledger)?
            .write_all(format!("{CARRIED}\n").as_bytes())?;
    }
    let spent: u64 = fs::read_to_string(ledger)?.trim().parse()?;
    require(
        spent >= CARRIED && spent.checked_add(charge).is_some_and(|s| s <= CAP),
        "original aggregate compile budget refused",
    )?;
    // Full allowance reserved before spawning; never refund a failed attempt.
    fs::write(ledger, format!("{}\n", spent + charge))?;
    fs::write(
        out.join("budget-reservation.txt"),
        format!(
            "old_carried={CARRIED}\nbefore={spent}\ncharge={charge}\nafter={}\ncap={CAP}\n",
            spent + charge
        ),
    )?;
    let before = resources(target)?;
    fs::write(out.join("prelaunch-resources.txt"), format!("{before:?}\n"))?;
    require(
        !refuse(before.0, before.1, before.2, before.3),
        "original resource prelaunch refusal",
    )?;
    let mut log = fs::File::create_new(out.join("resources.tsv"))?;
    writeln!(
        log,
        "target_bytes\tcgroup_memory_bytes\tpersistent_free_bytes\ttmpfs_free_bytes"
    )?;
    let mut child = ChildGuard(
        Command::new(command[0])
            .args(&command[1..])
            .stdout(Stdio::from(fs::File::create_new(out.join("build.stdout"))?))
            .stderr(Stdio::from(fs::File::create_new(out.join("build.stderr"))?))
            .process_group(0)
            .spawn()?,
    );
    fs::write(out.join("build.pid"), format!("{}\n", child.0.id()))?;
    let mut refused = false;
    let compiler_success = loop {
        capture(child.0.id(), &out, &mut 128)?;
        let v = resources(target)?;
        writeln!(log, "{}\t{}\t{}\t{}", v.0, v.1, v.2, v.3)?;
        log.flush()?;
        if refuse(v.0, v.1, v.2, v.3) {
            fs::write(out.join("resource-refusal.txt"), format!("{v:?}\n"))?;
            refused = true;
            terminate(&mut child.0);
        }
        if let Some(status) = child.0.try_wait()? {
            fs::write(
                out.join("build.exit"),
                format!("{}\n", status.code().unwrap_or(-1)),
            )?;
            break status.success() && !refused;
        }
        thread::sleep(Duration::from_secs(2));
    };
    let check = Command::new("sha256sum")
        .args([std::ffi::OsStr::new("-c"), guard.as_os_str()])
        .output()?;
    fs::write(out.join("input-postcheck.stdout"), check.stdout)?;
    fs::write(out.join("input-postcheck.stderr"), check.stderr)?;
    require(
        check.status.success(),
        "postbuild source/command/dependency guard failed",
    )?;
    require(
        compiler_success,
        "compiler failure/resource refusal; all raw evidence retained",
    )?;
    Ok(())
}

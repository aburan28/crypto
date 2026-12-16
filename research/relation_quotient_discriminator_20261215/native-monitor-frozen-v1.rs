//! Non-Root native link/run supervisor. Original Root3GiB gate stays in build-monitor-v1.
//! Same physical15GiB/growth6GiB/free1GiB caps; no Root compilation admitted here.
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

unsafe extern "C" {
    fn kill(pid: i32, signal: i32) -> i32;
}

fn bytes(path: &Path) -> std::io::Result<u64> {
    let mut total = 0u64;
    for entry in fs::read_dir(path)? {
        let entry = entry?;
        let meta = fs::symlink_metadata(entry.path())?;
        total = total
            .checked_add(if meta.is_dir() {
                bytes(&entry.path())?
            } else {
                meta.len()
            })
            .ok_or_else(|| std::io::Error::other("size overflow"))?;
    }
    Ok(total)
}
fn resources(target: &Path) -> std::io::Result<(u64, u64, u64, u64)> {
    let growth = bytes(target)?;
    let memory = fs::read_to_string("/sys/fs/cgroup/memory.current")?
        .trim()
        .parse()
        .map_err(std::io::Error::other)?;
    let free = Command::new("df")
        .args(["-B1", "--output=avail", "/workspace", "/dev/shm"])
        .output()?;
    if !free.status.success() {
        return Err(std::io::Error::other("df failed"));
    }
    let free: Vec<u64> = String::from_utf8_lossy(&free.stdout)
        .lines()
        .skip(1)
        .map(|v| v.trim().parse().map_err(std::io::Error::other))
        .collect::<Result<_, _>>()?;
    if free.len() != 2 {
        return Err(std::io::Error::other("free-space roster"));
    }
    Ok((growth, memory, free[0], free[1]))
}
fn capture(pid: u32, out: &Path, budget: &mut usize) -> std::io::Result<()> {
    if *budget == 0 {
        return Ok(());
    }
    *budget -= 1;
    let proc = format!("/proc/{pid}");
    if let Ok(raw) = fs::read(format!("{proc}/cmdline")) {
        let args: Vec<_> = raw.split(|v| *v == 0).collect();
        let rustc = args.first().is_some_and(|name| {
            Path::new(std::ffi::OsStr::from_bytes(name)).file_name()
                == Some(std::ffi::OsStr::new("rustc"))
        });
        let is_root = rustc;
        if is_root && !out.join("actual-compiler-argv.nul").exists() {
            let mut f = fs::File::create_new(out.join("actual-compiler-argv.nul"))?;
            f.write_all(&raw)?;
            fs::write(out.join("actual-compiler-pid.txt"), format!("{pid}\n"))?;
        }
    }
    if let Ok(children) = fs::read_to_string(format!("{proc}/task/{pid}/children")) {
        for child in children.split_whitespace() {
            if let Ok(child) = child.parse() {
                capture(child, out, budget)?;
            }
        }
    } else {
        // This kernel omits the children file: bounded status-only PPid scan.
        for entry in fs::read_dir("/proc")?.take(8192) {
            let entry = entry?;
            let Some(child) = entry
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
                    capture(child, out, budget)?;
                }
            }
        }
    }
    Ok(())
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

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args_os().collect();
    if args.len() != 4 {
        return Err("usage: monitor target evidence argv.nul".into());
    }
    let target = Path::new(&args[1]);
    let out = Path::new(&args[2]);
    let raw = fs::read(&args[3])?;
    use std::os::unix::ffi::OsStrExt;
    let command: Vec<_> = raw
        .split(|v| *v == 0)
        .filter(|a| !a.is_empty())
        .map(std::ffi::OsStr::from_bytes)
        .collect();
    if command.is_empty() {
        return Err("empty command".into());
    }
    if command
        .windows(2)
        .any(|a| a[0] == "--crate-name" && a[1] == "crypto_lib")
        || command.iter().any(|a| *a == "--crate-name=crypto_lib")
    {
        return Err("Root compilation forbidden in native-only supervisor; original Root admission required".into());
    }
    fs::create_dir(out)?;
    let before = resources(target)?;
    fs::write(out.join("prelaunch-resources.txt"), format!("{before:?}\n"))?;
    if before.1 > 6442450944 || before.2 < 1073741824 || before.3 < 1073741824 {
        fs::write(
            out.join("prelaunch-refusal.txt"),
            "original memory/free floor failed; no child spawned\n",
        )?;
        return Err("prelaunch resource refusal".into());
    }
    let mut log = fs::File::create_new(out.join("resources.tsv"))?;
    writeln!(
        log,
        "target_bytes\tgrowth_bytes\tcgroup_memory_bytes\tpersistent_free_bytes\ttmpfs_free_bytes"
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
    loop {
        capture(child.0.id(), out, &mut 128)?;
        let values = resources(target)?;
        let growth = values.0.checked_sub(292309220).ok_or("target shrank")?;
        writeln!(
            log,
            "{}\t{growth}\t{}\t{}\t{}",
            values.0, values.1, values.2, values.3
        )?;
        log.flush()?;
        if growth > 6442450944
            || values.1 > 15032385536
            || values.2 < 1073741824
            || values.3 < 1073741824
        {
            fs::write(
                out.join("resource-refusal.txt"),
                format!("{values:?}; growth={growth}\n"),
            )?;
            refused = true;
            terminate(&mut child.0);
        }
        if let Some(status) = child.0.try_wait()? {
            fs::write(
                out.join("build.exit"),
                format!("{}\n", status.code().unwrap_or(-1)),
            )?;
            fs::write(
                out.join("resource-monitor-finished.txt"),
                format!("resource_refused={refused}\n"),
            )?;
            break;
        }
        thread::sleep(Duration::from_secs(2));
    }
    Ok(())
}

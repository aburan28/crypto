//! Read-only advice on declared experiment artifacts, preserving on-disk data.
use std::{
    fs,
    io::Write,
    os::unix::{fs::MetadataExt, io::AsRawFd},
    path::{Path, PathBuf},
};

unsafe extern "C" {
    fn posix_fadvise(fd: i32, offset: i64, len: i64, advice: i32) -> i32;
}
const POSIX_FADV_DONTNEED: i32 = 4;

fn quote(s: &str) -> String {
    let mut out = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if c < ' ' => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}
fn memory() -> Result<u64, Box<dyn std::error::Error>> {
    Ok(fs::read_to_string("/sys/fs/cgroup/memory.current")?
        .trim()
        .parse()?)
}
fn collect(root: &Path, files: &mut Vec<PathBuf>) -> Result<(), Box<dyn std::error::Error>> {
    for entry in fs::read_dir(root)? {
        let entry = entry?;
        let kind = entry.file_type()?;
        if kind.is_dir() {
            collect(&entry.path(), files)?;
        } else if kind.is_file() {
            files.push(entry.path());
        }
        // Do not follow symlinks outside the explicitly supplied roots.
    }
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().collect();
    if args.len() < 3 {
        return Err("usage: cache-advice NEW_RESULT EXPERIMENT_ROOT...".into());
    }
    let result = Path::new(&args[1]);
    if result.exists() {
        return Err("result exists; no implicit retry".into());
    }
    let mut files = vec![];
    let mut roots = vec![];
    for arg in &args[2..] {
        let root = Path::new(arg).canonicalize()?;
        let name = root
            .file_name()
            .and_then(|s| s.to_str())
            .ok_or("root name")?;
        if root.parent() != Some(Path::new("/workspace")) || !name.starts_with("relation-") {
            return Err("only explicit /workspace/relation-* experiment roots allowed".into());
        }
        roots.push(root.clone());
        collect(&root, &mut files)?;
    }
    files.sort();
    files.dedup();
    let before = memory()?;
    let before_stat = fs::read_to_string("/sys/fs/cgroup/memory.stat")?;
    let mut rows = vec![];
    let mut bytes = 0u64;
    let mut failures = 0u64;
    for path in &files {
        let original = fs::metadata(path)?;
        let file = fs::File::open(path)?;
        // This only requests reclamation of clean cached pages. No write,
        // truncation, sync, unlink, permissions or cgroup-limit operation.
        let code = unsafe { posix_fadvise(file.as_raw_fd(), 0, 0, POSIX_FADV_DONTNEED) };
        let after = fs::metadata(path)?;
        if (
            original.dev(),
            original.ino(),
            original.len(),
            original.mode(),
            original.mtime(),
            original.mtime_nsec(),
        ) != (
            after.dev(),
            after.ino(),
            after.len(),
            after.mode(),
            after.mtime(),
            after.mtime_nsec(),
        ) {
            return Err(format!("artifact metadata changed: {}", path.display()).into());
        }
        if code != 0 {
            failures += 1;
        }
        bytes = bytes
            .checked_add(original.len())
            .ok_or("byte count overflow")?;
        rows.push(format!(
            "{{\"path\":{},\"bytes\":{},\"advice_errno\":{},\"inode_mode_size_mtime_equal\":true}}",
            quote(&path.to_string_lossy()),
            original.len(),
            code
        ));
    }
    std::thread::sleep(std::time::Duration::from_secs(2));
    let after = memory()?;
    let after_stat = fs::read_to_string("/sys/fs/cgroup/memory.stat")?;
    let reduction = before.saturating_sub(after);
    let condition = reduction >= 1_073_741_824 && after <= 3_221_225_472 && failures == 0;
    let mut output = fs::OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(result)?;
    writeln!(output,"{{\"schema\":\"readonly-artifact-cache-advice/v1\",\"roots\":[{}],\"regular_files\":{},\"artifact_bytes\":{},\"advice_errors\":{},\"before_memory_bytes\":{},\"after_memory_bytes\":{},\"reduction_bytes\":{},\"predeclared_initial_condition_met\":{},\"before_memory_stat\":{},\"after_memory_stat\":{},\"artifact_writes_or_deletes\":false,\"symlinks_followed\":false,\"memory_limits_changed\":false,\"Root_retry_from_this_tool\":false,\"records\":[{}]}}",roots.iter().map(|p|quote(&p.to_string_lossy())).collect::<Vec<_>>().join(","),files.len(),bytes,failures,before,after,reduction,condition,quote(&before_stat),quote(&after_stat),rows.join(","))?;
    output.sync_all()?;
    println!(
        "read-only advice: files={}, before={}, after={}, reduction={}, condition={}, errors={}",
        files.len(),
        before,
        after,
        reduction,
        condition,
        failures
    );
    Ok(())
}

//! Enforce a process-tree RSS and wall-time cap for local certificate commands.
//!
//! Linux `RLIMIT_AS` limits virtual address space, not resident memory, and is
//! therefore not a faithful implementation of an RSS protocol. This wrapper
//! samples the complete child process tree, kills its process group if the
//! aggregate resident set crosses the frozen cap, and writes an immutable
//! receipt.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, OpenOptions};
use std::io::Write as _;
use std::os::unix::process::{CommandExt as _, ExitStatusExt as _};
use std::process::Command;
use std::thread;
use std::time::{Duration, Instant};

const POLL_INTERVAL: Duration = Duration::from_millis(10);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct ProcessSample {
    ppid: u32,
    rss_bytes: u64,
}

fn parse_status(input: &str) -> Option<ProcessSample> {
    let mut ppid = None;
    let mut rss_bytes = None;
    for line in input.lines() {
        if let Some(value) = line.strip_prefix("PPid:") {
            ppid = value.trim().parse::<u32>().ok();
        }
        if let Some(value) = line.strip_prefix("VmRSS:") {
            let fields: Vec<&str> = value.split_whitespace().collect();
            if fields.len() == 2 && fields[1] == "kB" {
                rss_bytes = fields[0]
                    .parse::<u64>()
                    .ok()
                    .and_then(|kib| kib.checked_mul(1024));
            }
        }
    }
    Some(ProcessSample {
        ppid: ppid?,
        rss_bytes: rss_bytes.unwrap_or(0),
    })
}

fn snapshot() -> BTreeMap<u32, ProcessSample> {
    let mut samples = BTreeMap::new();
    let Ok(entries) = fs::read_dir("/proc") else {
        return samples;
    };
    for entry in entries.flatten() {
        let Some(name) = entry.file_name().to_str().map(str::to_owned) else {
            continue;
        };
        let Ok(pid) = name.parse::<u32>() else {
            continue;
        };
        let Ok(status) = fs::read_to_string(entry.path().join("status")) else {
            continue;
        };
        if let Some(sample) = parse_status(&status) {
            samples.insert(pid, sample);
        }
    }
    samples
}

fn tree_rss(root: u32, samples: &BTreeMap<u32, ProcessSample>) -> Option<u64> {
    if !samples.contains_key(&root) {
        return None;
    }
    let mut members = BTreeSet::from([root]);
    loop {
        let before = members.len();
        for (&pid, sample) in samples {
            if members.contains(&sample.ppid) {
                members.insert(pid);
            }
        }
        if members.len() == before {
            break;
        }
    }
    members.into_iter().try_fold(0u64, |total, pid| {
        total.checked_add(samples.get(&pid)?.rss_bytes)
    })
}

fn kill_group(pid: u32) {
    // The child starts a new process group whose id is its pid. A negative pid
    // therefore reaches the child and every descendant still in that group.
    unsafe {
        libc::kill(-(pid as i32), libc::SIGKILL);
    }
}

fn write_receipt(
    path: &str,
    command: &[String],
    rss_cap_bytes: u64,
    timeout_seconds: u64,
    peak_tree_rss_bytes: u64,
    elapsed_millis: u128,
    termination: &str,
    exit_code: Option<i32>,
    exit_signal: Option<i32>,
) -> Result<(), Box<dyn std::error::Error>> {
    let cap_pass = u8::from(peak_tree_rss_bytes <= rss_cap_bytes && termination == "exit");
    let mut file = OpenOptions::new().write(true).create_new(true).open(path)?;
    writeln!(file, "schema=pplus-s5-resource-cap/v1")?;
    writeln!(file, "command={command:?}")?;
    writeln!(file, "rss_scope=aggregate_process_tree_current_samples")?;
    writeln!(file, "rss_cap_bytes={rss_cap_bytes}")?;
    writeln!(file, "timeout_seconds={timeout_seconds}")?;
    writeln!(file, "poll_interval_millis={}", POLL_INTERVAL.as_millis())?;
    writeln!(file, "peak_tree_rss_bytes={peak_tree_rss_bytes}")?;
    writeln!(file, "elapsed_millis={elapsed_millis}")?;
    writeln!(file, "termination={termination}")?;
    writeln!(file, "exit_code={exit_code:?}")?;
    writeln!(file, "exit_signal={exit_signal:?}")?;
    writeln!(file, "cap_pass={cap_pass}")?;
    Ok(())
}

fn parse_u64(label: &str, value: &str) -> Result<u64, Box<dyn std::error::Error>> {
    let parsed = value.parse::<u64>()?;
    if parsed == 0 {
        return Err(format!("{label} must be positive").into());
    }
    Ok(parsed)
}

fn run() -> Result<i32, Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some(separator) = args.iter().position(|arg| arg == "--") else {
        return Err("missing -- command separator".into());
    };
    if separator != 6 || args.len() < 8 {
        return Err("usage: invariant_norm_capped --rss-bytes LIMIT --timeout-secs SECONDS --receipt PATH -- COMMAND [ARG ...]".into());
    }
    if args[0] != "--rss-bytes" || args[2] != "--timeout-secs" || args[4] != "--receipt" {
        return Err("resource-cap options are out of canonical order".into());
    }
    let rss_cap_bytes = parse_u64("RSS cap", &args[1])?;
    let timeout_seconds = parse_u64("timeout", &args[3])?;
    let receipt_path = &args[5];
    let command = &args[separator + 1..];

    let mut child = Command::new(&command[0])
        .args(&command[1..])
        .process_group(0)
        .spawn()?;
    let root = child.id();
    let started = Instant::now();
    let timeout = Duration::from_secs(timeout_seconds);
    let mut peak_tree_rss_bytes = 0u64;
    let (termination, status) = loop {
        if let Some(current) = tree_rss(root, &snapshot()) {
            peak_tree_rss_bytes = peak_tree_rss_bytes.max(current);
            if current > rss_cap_bytes {
                kill_group(root);
                break ("rss_cap", child.wait()?);
            }
        }
        if let Some(status) = child.try_wait()? {
            break ("exit", status);
        }
        if started.elapsed() > timeout {
            kill_group(root);
            break ("timeout", child.wait()?);
        }
        thread::sleep(POLL_INTERVAL);
    };
    let elapsed_millis = started.elapsed().as_millis();
    write_receipt(
        receipt_path,
        command,
        rss_cap_bytes,
        timeout_seconds,
        peak_tree_rss_bytes,
        elapsed_millis,
        termination,
        status.code(),
        status.signal(),
    )?;
    println!("termination={termination}");
    println!("peak_tree_rss_bytes={peak_tree_rss_bytes}");
    println!("receipt={receipt_path}");
    if termination == "exit" {
        Ok(status.code().unwrap_or(1))
    } else {
        Ok(1)
    }
}

fn main() {
    match run() {
        Ok(code) => std::process::exit(code),
        Err(error) => {
            eprintln!("resource-cap error: {error}");
            std::process::exit(2);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn status_parser_uses_kib_units() {
        assert_eq!(
            parse_status("Name:\ttest\nPPid:\t7\nVmRSS:\t123 kB\n"),
            Some(ProcessSample {
                ppid: 7,
                rss_bytes: 125_952,
            })
        );
    }

    #[test]
    fn tree_sum_includes_transitive_descendants_only() {
        let samples = BTreeMap::from([
            (
                10,
                ProcessSample {
                    ppid: 1,
                    rss_bytes: 5,
                },
            ),
            (
                11,
                ProcessSample {
                    ppid: 10,
                    rss_bytes: 7,
                },
            ),
            (
                12,
                ProcessSample {
                    ppid: 11,
                    rss_bytes: 9,
                },
            ),
            (
                20,
                ProcessSample {
                    ppid: 1,
                    rss_bytes: 100,
                },
            ),
        ]);
        assert_eq!(tree_rss(10, &samples), Some(21));
        assert_eq!(tree_rss(99, &samples), None);
    }
}

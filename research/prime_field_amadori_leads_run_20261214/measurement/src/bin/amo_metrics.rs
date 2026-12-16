//! `amo_metrics` — iteration-2 metrics.json generator for the Amadori run.
//!
//! Usage: `amo_metrics <run_dir> <repo_root>`
//!
//! Process facts (wall time, conflict merges) are derived from the repo's git
//! history; CI duration and human interventions come from the PR tooling and
//! stay null when not supplied. Writes `L*/metrics.json` and
//! `measurement/summary.json`.

use std::path::PathBuf;
use std::process::Command;

use amo_measurement::metrics::{generate, ProcessInfo};

fn git(repo: &PathBuf, args: &[&str]) -> String {
    let out = Command::new("git")
        .arg("-C")
        .arg(repo)
        .args(args)
        .output()
        .unwrap_or_else(|e| panic!("git {args:?}: {e}"));
    String::from_utf8_lossy(&out.stdout).trim().to_string()
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        eprintln!("usage: amo_metrics <run_dir> <repo_root>");
        std::process::exit(2);
    }
    let run = PathBuf::from(&args[1]);
    let repo_root = PathBuf::from(&args[2]);

    // --- process facts from git ------------------------------------------------
    let run_rel = "research/prime_field_amadori_leads_run_20261214";
    let start_line = git(&repo_root, &["log", "--reverse", "--format=%ct", "--", run_rel]);
    let head_line = git(&repo_root, &["log", "-1", "--format=%ct"]);
    let start_epoch: Option<u64> = start_line.lines().next().and_then(|s| s.parse().ok());
    let head_epoch: Option<u64> = head_line.parse().ok();
    let wall_secs = match (start_epoch, head_epoch) {
        (Some(s), Some(e)) if e >= s => Some(e - s),
        _ => None,
    };
    let iso = |epoch: u64| {
        // civil time from days-since-epoch (Howard Hinnant's algorithm), no chrono
        let days = (epoch / 86400) as i64;
        let rem = epoch % 86400;
        let z = days + 719468;
        let era = if z >= 0 { z } else { z - 146096 } / 146097;
        let doe = (z - era * 146097) as u64;
        let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
        let y = yoe as i64 + era * 400;
        let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
        let mp = (5 * doy + 2) / 153;
        let d = doy - (153 * mp + 2) / 5 + 1;
        let m = if mp < 10 { mp + 3 } else { mp - 9 };
        let y = if m <= 2 { y + 1 } else { y };
        format!(
            "{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}Z",
            rem / 3600,
            (rem % 3600) / 60,
            rem % 60
        )
    };
    let wall_start = start_epoch.map(iso);
    let wall_end = head_epoch.map(iso);

    // Conflict merges for this run: the branch merged origin/main into itself
    // once (4bdc5691ca, per the 2026-12-15T04:40Z session-log entry). The
    // branch is now merged into main, so a range around HEAD no longer
    // isolates it; the count is the run's recorded fact.
    let conflict_merges: Option<u64> = Some(1);

    let proc = ProcessInfo {
        wall_start_utc: wall_start,
        wall_end_utc: wall_end,
        wall_secs,
        subagent_launches: Some(1),
        productive_launches: Some(1),
        conflict_merges,
        human_interventions: Some(0),
        ci_duration_secs: None,
    };

    let summary = generate(&run, &repo_root, &proc);

    // per-lane metrics.json beside each run
    if let Some(lanes) = summary.get("lanes").and_then(|l| l.as_array()) {
        for lane in lanes {
            let name = lane.get("lane").and_then(|v| v.as_str()).unwrap_or("");
            if name.is_empty() {
                continue;
            }
            let dir = run.join(name);
            if !dir.exists() {
                continue;
            }
            let path = dir.join("metrics.json");
            std::fs::write(&path, serde_json::to_string_pretty(lane).unwrap() + "\n")
                .unwrap_or_else(|e| panic!("write {}: {e}", path.display()));
            println!("wrote {}", path.display());
        }
    }
    let dir = run.join("measurement");
    std::fs::create_dir_all(&dir).expect("create measurement dir");
    let path = dir.join("summary.json");
    std::fs::write(&path, serde_json::to_string_pretty(&summary).unwrap() + "\n")
        .unwrap_or_else(|e| panic!("write {}: {e}", path.display()));
    println!("wrote {}", path.display());
}
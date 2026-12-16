//! `amo_replay` — independent replay of the Amadori L1-L6 records.
//!
//! Usage: `amo_replay <run_dir> <repo_root> [--check-only]`
//!
//! Writes `L*/replay-receipt.json` and `measurement/replay-summary.json`
//! beside the records (unless `--check-only`), and prints a summary.

use std::path::PathBuf;

use amo_measurement::replay::*;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        eprintln!("usage: amo_replay <run_dir> <repo_root> [--check-only]");
        std::process::exit(2);
    }
    let run = PathBuf::from(&args[1]);
    let repo_root = PathBuf::from(&args[2]);
    let check_only = args.contains(&"--check-only".to_string());

    let mut reports: Vec<LaneReport> = Vec::new();
    reports.push(verify_sidecars(&run, &repo_root));
    let mut cache: amo_measurement::replay::FixtureCache = Default::default();
    reports.push(replay_l1(&run, &mut cache));
    reports.push(replay_l2(&run, &mut cache));
    reports.push(replay_l3(&run, &mut cache));
    reports.push(replay_l4(&run, &mut cache));
    reports.push(replay_l5(&run));
    reports.push(replay_l6(&run, &mut cache));

    let mut total_checks = 0usize;
    let mut total_mismatches = 0usize;
    let mut total_accepted = 0usize;
    let mut total_replayed = 0usize;

    for rep in &reports {
        total_checks += rep.checks.len();
        total_mismatches += rep.mismatches();
        total_accepted += rep.accepted_cases;
        total_replayed += rep.replayed_cases;
        println!(
            "{}: {} checks, {} mismatches, accepted {} replayed {} (coverage {:.3})",
            rep.lane,
            rep.checks.len(),
            rep.mismatches(),
            rep.accepted_cases,
            rep.replayed_cases,
            if rep.accepted_cases == 0 {
                1.0
            } else {
                rep.replayed_cases as f64 / rep.accepted_cases as f64
            }
        );
        for c in rep.checks.iter().filter(|c| !c.ok) {
            println!("  MISMATCH [{}] {} — {}: {}", c.kind, c.case, c.claim, c.detail);
        }
        if !check_only {
            let out = run.join(format!("{}/replay-receipt.json", rep.lane));
            let parent = out.parent().unwrap();
            if parent.exists() || rep.lane == "integrity" {
                if rep.lane == "integrity" {
                    let dir = run.join("measurement");
                    std::fs::create_dir_all(&dir).expect("create measurement dir");
                    let path = dir.join("integrity-receipt.json");
                    std::fs::write(&path, serde_json::to_string_pretty(&rep.to_json()).unwrap() + "\n")
                        .expect("write integrity receipt");
                    println!("wrote {}", path.display());
                } else {
                    std::fs::write(&out, serde_json::to_string_pretty(&rep.to_json()).unwrap() + "\n")
                        .expect("write receipt");
                    println!("wrote {}", out.display());
                }
            } else {
                println!("(lane dir missing; receipt not written for {})", rep.lane);
            }
        }
    }

    let summary = serde_json::json!({
        "schema": "amo-replay-summary/v1",
        "generated_utc": now_utc(),
        "reports": reports.iter().map(|r| serde_json::json!({
            "lane": r.lane,
            "checks_total": r.checks.len(),
            "checks_passed": r.checks.len() - r.mismatches(),
            "mismatches": r.mismatches(),
            "accepted_cases": r.accepted_cases,
            "independent_replay_cases": r.replayed_cases,
            "coverage": if r.accepted_cases == 0 {
                1.0
            } else {
                r.replayed_cases as f64 / r.accepted_cases as f64
            },
            "uncovered": r.uncovered,
            "limitations": r.limitations,
            "mismatch_details": r.checks.iter().filter(|c| !c.ok)
                .map(|c| serde_json::json!({"kind": c.kind, "case": c.case, "claim": c.claim, "detail": c.detail}))
                .collect::<Vec<_>>(),
        })).collect::<Vec<_>>(),
        "totals": {
            "checks": total_checks,
            "mismatches": total_mismatches,
            "accepted_cases": total_accepted,
            "independent_replay_cases": total_replayed,
            "coverage": if total_accepted == 0 { 1.0 } else { total_replayed as f64 / total_accepted as f64 },
        },
    });
    if !check_only {
        let dir = run.join("measurement");
        std::fs::create_dir_all(&dir).expect("create measurement dir");
        let path = dir.join("replay-summary.json");
        std::fs::write(&path, serde_json::to_string_pretty(&summary).unwrap() + "\n").expect("write summary");
        println!("wrote {}", path.display());
    }

    println!(
        "TOTAL: {} checks, {} mismatches, accepted {} replayed {} coverage {:.4}",
        total_checks,
        total_mismatches,
        total_accepted,
        total_replayed,
        if total_accepted == 0 {
            1.0
        } else {
            total_replayed as f64 / total_accepted as f64
        }
    );
    if total_mismatches > 0 {
        std::process::exit(1);
    }
}

fn now_utc() -> String {
    // no chrono dependency: seconds-since-epoch -> rough ISO string is enough
    // for a receipt; exact wall time is carried by the file mtimes and git.
    let d = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_secs();
    format!("epoch {d}")
}
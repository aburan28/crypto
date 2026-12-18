//! A/B analysis for the index-calculus end-to-end optimization loop
//! (`research/ic_e2e_perf_20261215/PROTOCOL.md`).
//!
//! Each input is one `ic_e2e_benchmark.py run` output directory, labeled on
//! the command line (`label=path`).  For every rung it collects the report's
//! own phase walls — IC precompute (select + collect + logs), pair table,
//! descent, and the ρ baseline — plus the pinned counters, then prints
//! per-label median [min, max] and, when every label holds the same number
//! of runs, the paired per-round ratios (round *i* is the *i*-th run of each
//! label in the order the directories were given, which is how the caller
//! interleaves them).  A counter that differs between labels is flagged: the
//! loop keeps only changes that move no pinned counter.
//!
//! Wall time is evidence, never the headline (AGENTS.md §6); this tool only
//! arranges what the runs already recorded.

use serde_json::Value;
use std::collections::BTreeMap;

fn lookup<'a>(v: &'a Value, path: &[&str]) -> Option<&'a Value> {
    let mut node = v;
    for key in path {
        if let Some(stages) = key.strip_prefix("stages.") {
            node = node
                .get("stages")
                .and_then(|s| s.as_array())?
                .iter()
                .find(|s| s.get("stage").and_then(|g| g.as_str()) == Some(stages))?;
        } else {
            node = node.get(key)?;
        }
    }
    Some(node)
}

fn seconds(v: &Value, path: &[&str]) -> Option<f64> {
    lookup(v, path)?.as_f64()
}

fn counters(v: &Value) -> BTreeMap<String, i64> {
    let mut out = BTreeMap::new();
    let paths: &[(&str, &[&str])] = &[
        ("factor_base_points", &["factor_base", "points"]),
        ("factor_base_columns", &["factor_base", "columns"]),
        ("pair_table_stored_pairs", &["factor_base", "pair_table_stored_pairs"]),
        (
            "descent_trials",
            &["stages.baseline", "vs_rho", "ic", "descent_trials_total"],
        ),
        (
            "rho_iterations",
            &["stages.baseline", "vs_rho", "rho", "iterations_total"],
        ),
        (
            "collection_trials",
            &["stages.logs", "trials", "trials_total"],
        ),
        (
            "collection_summands_scanned",
            &["stages.logs", "summands_scanned", "summands_scanned_total"],
        ),
        (
            "collection_relations",
            &["stages.logs", "relations_loaded", "relations_total"],
        ),
    ];
    for (name, path) in paths {
        if let Some(n) = lookup(v, path).and_then(Value::as_i64) {
            out.insert(name.to_string(), n);
        }
    }
    if let Some(rows) = lookup(v, &["stages.baseline", "vs_rho", "targets_detail"]).and_then(Value::as_array) {
        let sum: i64 = rows
            .iter()
            .filter_map(|r| r.get("walk_group_additions").and_then(Value::as_i64))
            .sum();
        out.insert("rho_group_additions".into(), sum);
    }
    out
}

struct Run {
    rung: String,
    report: Value,
}

fn load(dir: &str) -> Vec<Run> {
    let mut runs = Vec::new();
    let out = std::path::Path::new(dir);
    let Ok(entries) = std::fs::read_dir(out) else { return runs };
    for entry in entries.flatten() {
        let path = entry.path();
        let Some(rung) = entry.file_name().to_str().map(str::to_string) else { continue };
        let report_path = path.join("report.json");
        let Ok(text) = std::fs::read_to_string(&report_path) else { continue };
        let Ok(report) = serde_json::from_str::<Value>(&text) else { continue };
        runs.push(Run {
            rung,
            report,
        });
    }
    runs.sort_by(|a, b| a.rung.cmp(&b.rung));
    runs
}

fn ic_whole(r: &Value) -> Option<f64> {
    let pre = seconds(r, &["stages.baseline", "vs_rho", "ic", "precompute_seconds"])?;
    let pair = seconds(r, &["stages.baseline", "vs_rho", "ic", "pair_table_seconds"])?;
    let desc = seconds(r, &["stages.baseline", "vs_rho", "ic", "descent_seconds_total"])?;
    Some(pre + pair + desc)
}

fn median(xs: &mut [f64]) -> f64 {
    xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = xs.len();
    if n % 2 == 1 {
        xs[n / 2]
    } else {
        (xs[n / 2 - 1] + xs[n / 2]) / 2.0
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() {
        eprintln!("usage: ic_e2e_ab label=run_dir [label=run_dir ...]");
        std::process::exit(2);
    }
    let mut labels: Vec<(String, Vec<Run>)> = Vec::new();
    for arg in &args {
        let Some((label, dir)) = arg.split_once('=') else {
            eprintln!("argument {arg:?} is not label=run_dir");
            std::process::exit(2);
        };
        labels.push((label.to_string(), load(dir)));
    }

    // Rungs in first-seen order.
    let mut rungs: Vec<String> = Vec::new();
    for (_, runs) in &labels {
        for r in runs {
            if !rungs.contains(&r.rung) {
                rungs.push(r.rung.clone());
            }
        }
    }

    for rung in &rungs {
        println!("\n== {rung} ==");
        let mut rows: Vec<(&str, Vec<f64>, Vec<f64>, Vec<f64>)> = Vec::new();
        let mut counter_sets: Vec<(String, BTreeMap<String, i64>)> = Vec::new();
        for (label, runs) in &labels {
            let mut whole = Vec::new();
            let mut pre = Vec::new();
            let mut desc = Vec::new();
            let mut rho = Vec::new();
            for run in runs.iter().filter(|r| &r.rung == rung) {
                if let Some(w) = ic_whole(&run.report) {
                    whole.push(w);
                }
                if let Some(p) = seconds(&run.report, &["stages.baseline", "vs_rho", "ic", "precompute_seconds"]) {
                    pre.push(p);
                }
                if let Some(d) = seconds(&run.report, &["stages.baseline", "vs_rho", "ic", "descent_seconds_total"]) {
                    desc.push(d);
                }
                if let Some(t) = seconds(&run.report, &["stages.baseline", "vs_rho", "rho", "seconds_total"]) {
                    rho.push(t);
                }
                counter_sets.push((label.clone(), counters(&run.report)));
            }
            rows.push((label, whole.clone(), pre.clone(), desc.clone()));
            let rho_med = if rho.is_empty() {
                "—".to_string()
            } else {
                format!("{:.4}", median(&mut rho.clone()))
            };
            let fmt = |v: &Vec<f64>| -> String {
                if v.is_empty() {
                    "—".into()
                } else {
                    let mut c = v.clone();
                    let m = median(&mut c);
                    let lo = c.iter().cloned().fold(f64::INFINITY, f64::min);
                    let hi = c.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                    format!("{m:.4} [{lo:.4}, {hi:.4}]")
                }
            };
            println!(
                "  {label:<24} n={:<2} IC whole {:>18}  precompute {:>18}  descent {:>18}  rho {rho_med}",
                whole.len(),
                fmt(&whole),
                fmt(&pre),
                fmt(&desc),
            );
        }
        // Counter identity across labels.
        let mut mismatch = false;
        if !counter_sets.is_empty() {
            let base = &counter_sets[0].1;
            for (i, (label, cs)) in counter_sets.iter().enumerate().skip(1) {
                if cs != base {
                    mismatch = true;
                    println!("  COUNTERS DIFFER: {label} run {i} vs label 0");
                    for (k, v) in base {
                        if cs.get(k) != Some(v) {
                            println!("    {k}: {} vs {}", v, cs.get(k).map(i64::to_string).unwrap_or("missing".into()));
                        }
                    }
                }
            }
            println!(
                "  counters: {} ({} runs)",
                if mismatch { "NOT identical across labels" } else { "identical across all runs" },
                counter_sets.len()
            );
        }
        // Paired per-round ratios when every label has equal run counts.
        let counts: Vec<usize> = rows
            .iter()
            .map(|(_, whole, _, _)| whole.len())
            .collect();
        if counts.windows(2).all(|w| w[0] == w[1]) && counts[0] > 1 && rows.len() > 1 {
            let n = counts[0];
            let base_label = &rows[0].0;
            for (label, whole, _, _) in rows.iter().skip(1) {
                let mut ratios = Vec::new();
                for i in 0..n {
                    if whole[i] > 0.0 {
                        ratios.push(rows[0].1[i] / whole[i]);
                    }
                }
                if !ratios.is_empty() {
                    let m = median(&mut ratios.clone());
                    println!(
                        "  paired {base_label}/{label} IC whole per round: median {m:.3}  [{:.3}, {:.3}]  (n={n})",
                        ratios.iter().cloned().fold(f64::INFINITY, f64::min),
                        ratios.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
                    );
                }
            }
        }
    }
}

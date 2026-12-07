//! Native paired replay of frozen PKM tower relation-generation fixtures.

use clap::Parser;
use num_bigint::BigInt;
use serde::Deserialize;
use serde_json::{json, Value};
use std::collections::BTreeSet;
use std::error::Error;
use std::fs::{self, File};
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

const SWITCHES: &[&str] = &[
    "F4_TOWER_BORROW_COEFFICIENTS",
    "F4_TOWER_SYMBOLIC_SUPPORT_ONLY",
    "F4_TOWER_STREAM_S_ROWS",
    "F4_TOWER_COMPACT_RESIDUES",
    "F4_TOWER_ROW_LOCAL_REDUCERS",
    "F4_TOWER_SERIAL_SINGLE_WORKER",
];

#[derive(Parser)]
struct Args {
    #[arg(long)]
    manifest: PathBuf,
    #[arg(long)]
    baseline: PathBuf,
    #[arg(long)]
    candidate: PathBuf,
    #[arg(long)]
    measure: PathBuf,
    #[arg(long)]
    out: PathBuf,
    #[arg(long, default_value_t = 5, value_parser = clap::value_parser!(u32).range(1..))]
    rounds: u32,
    #[arg(long, required = true, num_args = 1..)]
    cases: Vec<String>,
}

#[derive(Deserialize)]
struct Panel {
    workers: u32,
    solver_budget_seconds_per_target: u32,
    max_nnz: u32,
    cases: Vec<Case>,
}

#[derive(Deserialize)]
struct Case {
    name: String,
    p: String,
    kind: String,
    m: u32,
    depth: u32,
    curve: String,
    seed: u64,
}

#[derive(Clone, Copy)]
enum Arm {
    Control,
    RowLocal,
    Serial,
    Combined,
}

impl Arm {
    fn name(self) -> &'static str {
        match self {
            Self::Control => "control",
            Self::RowLocal => "row-local",
            Self::Serial => "serial",
            Self::Combined => "combined",
        }
    }

    fn switches(self) -> [bool; 6] {
        [
            false,
            false,
            false,
            false,
            matches!(self, Self::RowLocal | Self::Combined),
            matches!(self, Self::Serial | Self::Combined),
        ]
    }
}

fn verifies(row: &Value, relation: &[[String; 2]; 3]) -> bool {
    let parse = |s: &Value| s.as_str().and_then(|s| s.parse::<BigInt>().ok());
    let (Some(p), Some(a), Some(b), Some(target_x)) = (
        parse(&row["p"]),
        parse(&row["curve"]["a"]),
        parse(&row["curve"]["b"]),
        parse(&row["x_r"]),
    ) else {
        return false;
    };
    if p <= 2.into() {
        return false;
    }
    let residue = |v: BigInt| ((v % &p) + &p) % &p;
    let Some(points) = relation
        .iter()
        .map(|[x, y]| Some((x.parse::<BigInt>().ok()?, y.parse::<BigInt>().ok()?)))
        .collect::<Option<Vec<_>>>()
    else {
        return false;
    };
    let [(x1, y1), (x2, y2), (x3, y3)] = points.as_slice() else {
        return false;
    };
    if x3 != &target_x
        || points.iter().any(|(x, y)| {
            x < &0.into()
                || x >= &p
                || y < &0.into()
                || y >= &p
                || residue(y * y - x * x * x - &a * x - &b) != 0.into()
        })
    {
        return false;
    }
    let (num, den) = if x1 == x2 {
        if y1 != y2 {
            return false;
        }
        (3 * x1 * x1 + a, residue(2 * y1))
    } else {
        (y2 - y1, residue(x2 - x1))
    };
    if den == 0.into() {
        return false;
    }
    let slope = residue(num * den.modpow(&(&p - 2u32), &p));
    let x = residue(&slope * &slope - x1 - x2);
    let y = residue(slope * (x1 - &x) - y1);
    &x == x3 && &y == y3
}

fn run(
    args: &Args,
    panel: &Panel,
    case: &Case,
    count: u32,
    arm: Arm,
    prefix: &Path,
) -> Result<(Value, Vec<Value>), Box<dyn Error>> {
    let binary = match arm {
        Arm::Control => &args.baseline,
        _ => &args.candidate,
    };
    let output = prefix.with_extension("jsonl");
    let usage = prefix.with_extension("usage");
    let mut command = Command::new(&args.measure);
    command
        .arg(&usage)
        .arg(binary)
        .args(["--p", &case.p, "--engine", "generic", "--builder", "wide"])
        .args(["--kinds", &case.kind, "--m", &case.m.to_string()])
        .args(["--controls", "tower", "--t-min", &case.depth.to_string()])
        .args([
            "--max-t",
            &case.depth.to_string(),
            "--planted",
            &count.to_string(),
        ])
        .args(["--random", &count.to_string(), "--budget"])
        .arg(panel.solver_budget_seconds_per_target.to_string())
        .args(["--max-nnz", &panel.max_nnz.to_string(), "--verify"])
        .args(["--ladder-t", "none", "--ladder-g", "none"])
        .args(["--seed", &case.seed.to_string(), "--trace", "--out"])
        .arg(&output)
        .env("RAYON_NUM_THREADS", panel.workers.to_string())
        .env("PKM_TOWER_RECOVER_M2", "1")
        .stdout(File::create(prefix.with_extension("stdout"))?)
        .stderr(File::create(prefix.with_extension("stderr"))?);
    if case.curve != "random" {
        command.args(["--curve", &case.curve]);
    }
    for (&name, enabled) in SWITCHES.iter().zip(arm.switches()) {
        command.env(name, if enabled { "1" } else { "0" });
    }
    let started = Instant::now();
    let status = command.status()?;
    let read = |path: &Path| match fs::read_to_string(path) {
        Ok(text) => Ok(text),
        Err(err) if err.kind() == io::ErrorKind::NotFound => Ok(String::new()),
        Err(err) => Err(err),
    };
    let usage = read(&usage)?;
    let mut resources = usage.split_whitespace();
    let elapsed_ns = resources.next().map(str::parse::<u64>).transpose()?;
    let rss_kib = resources.next().map(str::parse::<u64>).transpose()?;
    let child_status = resources.next().map(str::parse::<i32>).transpose()?;

    let mut rows = Vec::new();
    let mut relations = BTreeSet::new();
    let mut failures = 0;
    let (mut success, mut timeouts, mut oversize, mut oracle_failures) = (0, 0, 0, 0);
    let (mut solver_ms, mut oracle_s, mut recovery_s) = (0.0, 0.0, 0.0);
    for line in read(&output)?.lines() {
        let Ok(mut row) = serde_json::from_str::<Value>(line) else {
            // A terminated child may leave a partially written last line.
            continue;
        };
        if row.get("target").is_none() {
            continue;
        }
        let too_large = row["oversize"] == true;
        let timed_out = row["timed_out"] == true && !too_large;
        oversize += usize::from(too_large);
        timeouts += usize::from(timed_out);
        if !too_large && !timed_out {
            oracle_failures += usize::from(row["verify"]["ok"] != true);
        }
        solver_ms += row["ms"].as_f64().unwrap_or_default();
        oracle_s += row["verify"]["seconds"].as_f64().unwrap_or_default();
        recovery_s += row["relation_recovery"]["seconds"]
            .as_f64()
            .unwrap_or_default();
        let mut verified = false;
        if let Some(recovered) = row["relation_recovery"]["relations"].as_array() {
            for relation in recovered {
                let Ok(relation) = serde_json::from_value::<[[String; 2]; 3]>(relation.clone())
                else {
                    failures += 1;
                    continue;
                };
                if verifies(&row, &relation) {
                    relations.insert(relation);
                    verified = true;
                } else {
                    failures += 1;
                }
            }
        } else if !too_large && !timed_out {
            failures += 1;
        }
        success += usize::from(verified);
        for name in ["ms", "wall_s"] {
            row.as_object_mut().unwrap().remove(name);
        }
        for name in ["verify", "relation_recovery"] {
            if let Some(details) = row[name].as_object_mut() {
                details.remove("seconds");
            }
        }
        rows.push(row);
    }
    let charged_ns = started.elapsed().as_nanos() as u64;
    let mut stage_ms = [0.0; 4];
    let mut steps_traced = 0;
    for line in read(&prefix.with_extension("stderr"))?.lines() {
        let Some((_, fields)) = line.split_once(" ms (rows ") else {
            continue;
        };
        let Some((fields, _)) = fields.split_once(')') else {
            continue;
        };
        let numbers: Vec<_> = fields
            .split([' ', ','])
            .filter_map(|word| word.parse::<f64>().ok())
            .collect();
        if numbers.len() == stage_ms.len() {
            for (total, ms) in stage_ms.iter_mut().zip(numbers) {
                *total += ms;
            }
            steps_traced += 1;
        }
    }
    let record = json!({
        "case": case.name,
        "targets": count * 2,
        "reported_targets": rows.len(),
        "arm": arm.name(),
        "command": format!("{command:?}"),
        "measurement_status": status.code(),
        "child_status": child_status,
        "elapsed_ns": elapsed_ns,
        "elapsed_including_independent_check_ns": charged_ns,
        "peak_process_rss_kib": rss_kib,
        "solver_ms": solver_ms,
        "oracle_s": oracle_s,
        "recovery_s": recovery_s,
        "steps_traced": steps_traced,
        "symbolic_ms_rounded": stage_ms[0],
        "triangular_ms_rounded": stage_ms[1],
        "residual_ms_rounded": stage_ms[2],
        "basis_update_ms_rounded": stage_ms[3],
        "oracle_failures": oracle_failures,
        "group_check_failures": failures,
        "oversize": oversize,
        "timeouts": timeouts,
        "attempts_with_verified_relations": success,
        "distinct_verified_relations": relations.len(),
        "verified_relation_keys": relations,
    });
    Ok((record, rows))
}

fn main() -> Result<(), Box<dyn Error>> {
    let args = Args::parse();
    let manifest = fs::read(&args.manifest)?;
    let panel: Panel = serde_json::from_slice(&manifest)?;
    for name in &args.cases {
        if !panel.cases.iter().any(|case| &case.name == name) {
            return Err(format!("unknown case {name}").into());
        }
    }
    fs::create_dir(&args.out)?;
    fs::write(args.out.join("panel.json"), manifest)?;
    let mut records = File::create(args.out.join("processes.jsonl"))?;
    let mut problems = 0;
    for case in panel
        .cases
        .iter()
        .filter(|case| args.cases.contains(&case.name))
    {
        for (mode, count) in [("cold", 1), ("repeated", 16)] {
            for variant in [Arm::RowLocal, Arm::Serial, Arm::Combined] {
                for round in 0..args.rounds {
                    let mut expected = None;
                    for (i, arm) in [Arm::Control, variant, variant, Arm::Control]
                        .into_iter()
                        .enumerate()
                    {
                        let prefix = args.out.join(format!(
                            "{}-{mode}-{}-{round}-{i}-{}",
                            case.name,
                            variant.name(),
                            arm.name(),
                        ));
                        let (mut record, rows) = run(&args, &panel, case, count, arm, &prefix)?;
                        let agrees = expected.as_ref().is_none_or(|control| control == &rows);
                        let complete = record["measurement_status"] == 0
                            && record["child_status"] == 0
                            && record["reported_targets"] == record["targets"]
                            && record["group_check_failures"] == 0
                            && record["oracle_failures"] == 0;
                        problems += usize::from(!agrees || !complete);
                        expected.get_or_insert(rows);
                        record["outcomes_match_first_control"] = json!(agrees);
                        record["mode"] = json!(mode);
                        record["variant"] = json!(variant.name());
                        record["round"] = json!(round);
                        record["invocation"] = json!(i);
                        writeln!(records, "{record}")?;
                    }
                }
            }
        }
    }
    if problems != 0 {
        return Err(format!(
            "{problems} failed or mismatched invocations; see raw process records"
        )
        .into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn checks_doubling_and_target_sign() {
        let row = json!({"p": "17", "curve": {"a": "2", "b": "2"}, "x_r": "6"});
        let relation =
            |y2, y3| [["5", "1"], ["5", y2], ["6", y3]].map(|point| point.map(String::from));
        assert!(verifies(&row, &relation("1", "3")));
        assert!(!verifies(&row, &relation("1", "14")));
        assert!(!verifies(&row, &relation("16", "3")));
    }
}

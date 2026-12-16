//! EXP-AMO-L4 driver: APS `m=4` split-`S_3` pair-root hash join.
//!
//! Toy parity panel (`P_toy` × seeds 0,1,2) and the charged ladder panel
//! (`P_ladder` × seeds 0,1,2 × balanced/unequal profiles) with the matched
//! negation-folded rho reference. Every case writes one JSON record with the
//! complete ledger; the protocol run record is appended separately.
//!
//! No PCC claim, leaderboard row or speed claim is produced here. All numbers
//! are `[pcc:unverified]`.
use std::{
    fs,
    path::PathBuf,
    time::{Duration, Instant},
};

use clap::{Parser, Subcommand};
use crypto_lib::cryptanalysis::aps_pair_root_join::{ladder_fixtures, toy_fixtures};
use crypto_lib::cryptanalysis::{
    aps_pair_root_join as prj, aps_rr_divisor as rr, aps_rr_native as rrn,
};
use serde::Serialize;

#[derive(Parser)]
#[command(about = "EXP-AMO-L4 pair-root join: toy parity and charged ladder; no scaling claims")]
struct Args {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Toy parity panel: join vs affine oracle vs Split4/Expanded4.
    ToyParity {
        /// Output directory for the per-case records.
        #[arg(long)]
        out: PathBuf,
        /// F4 degree bound for the comparison arms.
        #[arg(long, default_value_t = 24)]
        degree: u32,
        /// Per-arm solver budget in milliseconds.
        #[arg(long, default_value_t = 60000)]
        budget_ms: u64,
    },
    /// Charged ladder panel with matched rho.
    Ladder {
        /// Output directory for the per-case records.
        #[arg(long)]
        out: PathBuf,
    },
    /// Independent replay of ladder records against the evaluator custody.
    Replay {
        /// Directory containing ladder_*.json and ladder_*.evaluator.json.
        #[arg(long)]
        dir: PathBuf,
    },
    /// Comparison analysis of a ladder run: per-cell ratios vs matched rho
    /// and log-log slopes vs p, per the frozen protocol's decision rules.
    Analyse {
        /// Directory containing ladder_*.json and rho_*.json records.
        #[arg(long)]
        dir: PathBuf,
    },
    /// EXP-AMO-L2B panel: native non-F4 RR-divisor solver (toy + holdout
    /// cells against the oracle/Split4/Expanded4, ladder rungs against the
    /// exhaustive oracle, charged cost against the break-even ceiling).
    RrNative {
        /// Output directory for the per-cell records.
        #[arg(long)]
        out: PathBuf,
        /// F4 degree bound for the comparator arms.
        #[arg(long, default_value_t = 24)]
        degree: u32,
        /// Per-arm solver budget in milliseconds.
        #[arg(long, default_value_t = 60000)]
        budget_ms: u64,
        /// Skip the ladder rungs (toy + holdout cells only).
        #[arg(long, default_value_t = false)]
        skip_rungs: bool,
    },
    /// Both panels.
    All {
        /// Output directory for the per-case records.
        #[arg(long)]
        out: PathBuf,
    },
}

fn git_head() -> String {
    std::process::Command::new("git")
        .args(["rev-parse", "HEAD"])
        .output()
        .ok()
        .and_then(|o| String::from_utf8(o.stdout).ok())
        .unwrap_or_else(|| "unknown".into())
        .trim()
        .to_string()
}

fn write_json(path: &PathBuf, value: &impl Serialize) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).map_err(|e| e.to_string())?;
    }
    fs::write(
        path,
        serde_json::to_vec_pretty(value).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())
}

fn run_toy_parity(out: &PathBuf, degree: u32, budget_ms: u64) -> Result<(), String> {
    fs::create_dir_all(out).map_err(|e| e.to_string())?;
    let mut all_pass = true;
    for fx in toy_fixtures() {
        for replicate in 0u8..3 {
            // ── L4: join vs oracle vs Split4/Expanded4 ──
            let report = prj::toy_parity_case(
                &fx,
                replicate,
                degree,
                Duration::from_millis(budget_ms),
                &mut prj::Ledger::default(),
            )?;
            let path = out.join(format!("toy_parity_{}_rep{}.json", fx.id, replicate));
            write_json(&path, &report)?;
            println!(
                "L4 {} rep{}: verdict={} join==oracle={} split4_complete={} split4_verified==oracle={} expanded4_verified==oracle={} resultant={} planted={} near_miss={} (two_fp={}, irreducible={}, disc_zero={})",
                fx.id,
                replicate,
                report.verdict,
                report.join_matches_oracle,
                report.split4_complete,
                report.split4_verified_matches_oracle,
                report.expanded4_verified_matches_oracle,
                report.resultant_control_passed,
                report.controls.planted_common_root_verified,
                report.controls.near_miss_verified,
                report.controls.pairs_two_fp_roots,
                report.controls.pairs_irreducible,
                report.controls.pairs_discriminant_zero,
            );
            if report.verdict != "PARITY" {
                all_pass = false;
            }

            // ── L2 whole-V parity + the protocol's cost prediction ──
            let l2 = rr::l2_parity_case(
                &fx,
                replicate,
                degree,
                Duration::from_millis(budget_ms),
                &mut prj::Ledger::default(),
            )?;
            let path = out.join(format!("l2_full_{}_rep{}.json", fx.id, replicate));
            write_json(&path, &l2)?;
            println!(
                "L2 {} rep{}: verdict={} verified_tuples={} oracle_patterns={} classes={:?}",
                fx.id,
                replicate,
                l2.verdict,
                l2.l2_full_verified_tuples,
                l2.oracle_zero_sum_patterns,
                l2.boundary_classes,
            );
            if l2.verdict != "PARITY" {
                all_pass = false;
            }

            // charged cost per arm (field ops + group ops + solver counters)
            let c_l2 = l2.costs.l2_full.total_field_ops()
                + l2.costs.l2_full.total_group_ops()
                + l2.costs.f4_full.field_multiplications;
            let c_split4 = report.costs.split4.total_field_ops()
                + report.costs.split4.total_group_ops()
                + report.costs.split4_f4_field_mults;
            let c_expanded4 = report.costs.expanded4.total_field_ops()
                + report.costs.expanded4.total_group_ops()
                + report.costs.expanded4_f4_field_mults;
            let best_native = c_split4.min(c_expanded4);
            let ratio = if best_native > 0 {
                c_l2 as f64 / best_native as f64
            } else {
                f64::NAN
            };
            let cost_rec = serde_json::json!({
                "schema": "exp-amo-l2/cost/v1",
                "fixture_id": fx.id,
                "seed_id": replicate,
                "c_l2": c_l2,
                "c_split4": c_split4,
                "c_expanded4": c_expanded4,
                "best_native": best_native,
                "ratio_l2_over_best_native": ratio,
                "l2_f4_field_mults": l2.costs.f4_full.field_multiplications,
                "l2_f4_solving_degree": l2.costs.f4_full.solving_degree,
                "l2_f4_runs": l2.costs.f4_full.f4_runs,
                "split4_f4_field_mults": report.costs.split4_f4_field_mults,
                "split4_solving_degree": report.costs.split4_solving_degree,
                "expanded4_f4_field_mults": report.costs.expanded4_f4_field_mults,
                "expanded4_solving_degree": report.costs.expanded4_solving_degree,
                "note": "charged primitives: ledger field+group ops plus F4 row-reduction field multiplications; base generation shared and not double-charged",
            });
            let path = out.join(format!("l2_cost_{}_rep{}.json", fx.id, replicate));
            write_json(&path, &cost_rec)?;
            println!(
                "L2 {} rep{} cost: C_L2={} C_Split4={} C_Expanded4={} best={} ratio={:.3} (prediction: <=1.05 every cell, <0.90 one cell)",
                fx.id, replicate, c_l2, c_split4, c_expanded4, best_native, ratio,
            );

            // ── L2 per-part vs Split4/Expanded4 per-part sets ──
            let (_decoded, per_part, stats, _solve_led) = rr::l2_per_part_solve(
                &fx,
                replicate,
                degree,
                Duration::from_millis(budget_ms),
                &mut prj::Ledger::default(),
            )?;
            let split4_set: std::collections::HashSet<[usize; 4]> =
                report.split4_verified_tuples.iter().copied().collect();
            let expanded4_set: std::collections::HashSet<[usize; 4]> =
                report.expanded4_verified_tuples.iter().copied().collect();
            let per_part_matches_split4 = per_part == split4_set;
            let per_part_matches_expanded4 = per_part == expanded4_set;
            let pp = serde_json::json!({
                "schema": "exp-amo-l2/per-part/v1",
                "fixture_id": fx.id,
                "seed_id": replicate,
                "l2_per_part_tuples": per_part.len(),
                "split4_tuples": split4_set.len(),
                "expanded4_tuples": expanded4_set.len(),
                "matches_split4": per_part_matches_split4,
                "matches_expanded4": per_part_matches_expanded4,
                "f4_stats": stats,
            });
            let path = out.join(format!("l2_per_part_{}_rep{}.json", fx.id, replicate));
            write_json(&path, &pp)?;
            println!(
                "L2 {} rep{} per-part: tuples={} vs split4={} vs expanded4={} match_split4={} match_expanded4={}",
                fx.id,
                replicate,
                per_part.len(),
                split4_set.len(),
                expanded4_set.len(),
                per_part_matches_split4,
                per_part_matches_expanded4,
            );
            if !per_part_matches_split4 || !per_part_matches_expanded4 {
                all_pass = false;
            }
        }
    }
    if !all_pass {
        return Err("toy parity mismatch; see records".into());
    }
    Ok(())
}

fn run_ladder(out: &PathBuf) -> Result<(), String> {
    fs::create_dir_all(out).map_err(|e| e.to_string())?;
    let head = git_head();
    for fx in ladder_fixtures() {
        let curve = prj::validate_fixture(&fx, false, &mut prj::Ledger::default())?;
        let g = curve.point(fx.g.0, fx.g.1);
        for replicate in 0u8..3 {
            // evaluator custody: d from the frozen target-selection stream
            let d = prj::target_scalar(fx.id, replicate, fx.r);
            let q = {
                let mut led = prj::Ledger::default();
                let mut ctx = prj::GroupCtx {
                    f: &curve.f,
                    a: curve.a,
                    led: &mut led,
                };
                ctx.mul(g, d).ok_or("target construction failed")?
            };
            for &unequal in &[false, true] {
                let profile = if unequal { "unequal" } else { "balanced" };
                let mut led = prj::Ledger::default();
                let record = prj::ladder_case(&curve, g, q, fx.id, replicate, unequal, &mut led)?;
                let path = out.join(format!(
                    "ladder_{}_rep{}_{}.json",
                    fx.id, replicate, profile
                ));
                write_json(&path, &record)?;
                // evaluator manifest: the custody scalar, released with the record
                let evaluator = serde_json::json!({
                    "schema": "exp-amo-l4/evaluator-custody/v1",
                    "fixture_id": fx.id,
                    "seed_id": replicate,
                    "profile": profile,
                    "target_scalar": d,
                    "source_commit": head,
                });
                let ep = out.join(format!(
                    "ladder_{}_rep{}_{}.evaluator.json",
                    fx.id, replicate, profile
                ));
                write_json(&ep, &evaluator)?;
                println!(
                    "{} rep{} {}: status={} attempts={} field_ops={} group_ops={} native_work={} wall_ms={}",
                    fx.id,
                    replicate,
                    profile,
                    record.status,
                    record.attempts_used,
                    led.total_field_ops(),
                    led.total_group_ops(),
                    led.native_work(),
                    record.wall_ns / 1_000_000,
                );
            }
            // matched rho on the identical public target
            let rho_seed = prj::child_stream_seed(fx.id, replicate, "target-selection", 0);
            match prj::matched_rho(&curve, g, q, rho_seed) {
                Ok(rho) => {
                    let path = out.join(format!("rho_{}_rep{}.json", fx.id, replicate));
                    write_json(&path, &rho)?;
                    println!(
                        "{} rep{} rho: log={} total_steps={} table_adds={} table_doubles={} wall_s={:.3}",
                        fx.id,
                        replicate,
                        rho.log,
                        rho.total_steps,
                        rho.table_adds,
                        rho.table_doubles,
                        rho.wall_secs,
                    );
                }
                Err(e) => {
                    println!("{} rep{} rho: FAILED ({e})", fx.id, replicate);
                }
            }
        }
    }
    Ok(())
}

/// Independent replay: for every ladder record, recompute the scalar from
/// the relation labels, check it against the evaluator custody, and verify
/// the group identities [A]G + [B]Q = O and [d]G = Q from scratch. Writes
/// one replay receipt beside the records.
fn run_replay(dir: &PathBuf) -> Result<(), String> {
    use crypto_lib::cryptanalysis::prime_fast::inv_mod_u64;
    let fixtures = prj::ladder_fixtures();
    let head = git_head();
    let mut rec_paths: Vec<PathBuf> = fs::read_dir(dir)
        .map_err(|e| e.to_string())?
        .filter_map(|e| e.ok())
        .map(|e| e.path())
        .filter(|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .map(|n| {
                    n.starts_with("ladder_")
                        && n.ends_with(".json")
                        && !n.ends_with(".evaluator.json")
                })
                .unwrap_or(false)
        })
        .collect();
    rec_paths.sort();
    if rec_paths.is_empty() {
        return Err(format!(
            "no ladder_*.json records found in {}",
            dir.display()
        ));
    }
    let mut entries = Vec::new();
    let mut all_passed = true;
    for rp in &rec_paths {
        let name = rp
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("?")
            .to_string();
        let text = fs::read_to_string(rp).map_err(|e| e.to_string())?;
        let v: serde_json::Value = serde_json::from_str(&text).map_err(|e| e.to_string())?;
        let fixture_id = v["fixture_id"].as_str().ok_or("no fixture_id")?;
        let seed_id = v["seed_id"].as_u64().unwrap_or(0) as u8;
        let profile = v["profile"].as_str().unwrap_or("?").to_string();
        let fx = fixtures
            .iter()
            .find(|f| f.id == fixture_id)
            .ok_or_else(|| format!("unknown fixture {fixture_id}"))?;
        let outcome = &v["outcome"];
        let a_lab = outcome["a_label"].as_u64().ok_or("no a_label")?;
        let b_lab = outcome["b_label"].as_u64().ok_or("no b_label")?;
        let rec_scalar = outcome["recovered_scalar"].as_u64();
        let rec_verified = outcome["verified_group_identity"]
            .as_bool()
            .unwrap_or(false);
        let ep = {
            let mut s = rp.clone();
            let stem = s.file_stem().and_then(|x| x.to_str()).unwrap_or("x");
            s.set_file_name(format!("{stem}.evaluator.json"));
            s
        };
        let ev: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(&ep).map_err(|e| e.to_string())?)
                .map_err(|e| e.to_string())?;
        let d_eval = ev["target_scalar"].as_u64().ok_or("no target_scalar")?;
        let r = fx.r;
        // recompute d from the labels: d = A·(-B)^{-1} mod r
        let nb = (r - b_lab % r) % r;
        let d_rec = if nb == 0 {
            None
        } else {
            let dinv = inv_mod_u64(nb, r);
            Some(((a_lab as u128 * dinv as u128) % r as u128) as u64)
        };
        // curve arithmetic from the fixture alone
        let mut led = prj::Ledger::default();
        let curve = prj::validate_fixture(fx, false, &mut led)?;
        let g = curve.point(fx.g.0, fx.g.1);
        let mut ctx = prj::GroupCtx {
            f: &curve.f,
            a: curve.a,
            led: &mut led,
        };
        let q = ctx.mul(g, d_eval).ok_or("Q construction failed")?;
        let d_matches_custody = d_rec == Some(d_eval);
        let record_scalar_matches = rec_scalar == d_rec;
        let zero_sum_identity = {
            let ag = ctx.mul(g, a_lab).ok_or("[A]G failed")?;
            let bq = ctx.mul(q, b_lab).ok_or("[B]Q failed")?;
            ctx.add(Some(ag), Some(bq)).is_none() // None = point at infinity
        };
        let target_identity = ctx.mul(g, d_eval) == Some(q);
        let passed = d_matches_custody
            && record_scalar_matches
            && zero_sum_identity
            && target_identity
            && rec_verified;
        if !passed {
            all_passed = false;
        }
        println!(
            "replay {name}: d_rec={:?} d_custody={d_eval} custody_match={d_matches_custody} \
             record_match={record_scalar_matches} zero_sum={zero_sum_identity} \
             [d]G=Q={target_identity} record_verified={rec_verified} => {}",
            d_rec,
            if passed { "PASS" } else { "FAIL" },
        );
        entries.push(serde_json::json!({
            "record": name,
            "fixture_id": fixture_id,
            "seed_id": seed_id,
            "profile": profile,
            "a_label": a_lab,
            "b_label": b_lab,
            "d_recomputed_from_labels": d_rec,
            "d_evaluator_custody": d_eval,
            "d_matches_custody": d_matches_custody,
            "record_recovered_scalar_matches": record_scalar_matches,
            "zero_sum_identity_ok": zero_sum_identity,
            "target_identity_ok": target_identity,
            "record_verified_group_identity": rec_verified,
            "passed": passed,
        }));
    }
    let receipt = serde_json::json!({
        "schema": "exp-amo-l4/replay-receipt/v1",
        "source_commit": head,
        "records_dir": dir.display().to_string(),
        "cases": entries.len(),
        "all_passed": all_passed,
        "entries": entries,
    });
    let out_path = dir.join("replay_receipt.json");
    write_json(&out_path, &receipt)?;
    println!(
        "replay receipt: {} ({} cases, all_passed={all_passed})",
        out_path.display(),
        entries.len()
    );
    if !all_passed {
        return Err("replay found mismatches; see receipt".into());
    }
    Ok(())
}

/// Comparison analysis under the frozen protocol's decision rules:
/// per-class ratios vs matched rho (no cross-class conversion; the repo
/// rho reference exposes group-op counters only, so the field class is
/// one-sided and declared), and per-replicate log-log OLS slopes of cost
/// vs p over the three rungs.
fn run_analyse(dir: &PathBuf) -> Result<(), String> {
    let fixtures = prj::ladder_fixtures();
    let rungs: Vec<(&str, f64)> = fixtures.iter().map(|f| (f.id, f.p as f64)).collect();
    let mut cells: Vec<serde_json::Value> = Vec::new();
    for fx in &fixtures {
        for rep in 0u8..3 {
            for &unequal in &[false, true] {
                let profile = if unequal { "unequal" } else { "balanced" };
                let rp = dir.join(format!("ladder_{}_rep{}_{}.json", fx.id, rep, profile));
                let text = fs::read_to_string(&rp).map_err(|e| format!("{}: {e}", rp.display()))?;
                let v: serde_json::Value =
                    serde_json::from_str(&text).map_err(|e| e.to_string())?;
                let rho_path = dir.join(format!("rho_{}_rep{}.json", fx.id, rep));
                let rho_text = fs::read_to_string(&rho_path)
                    .map_err(|e| format!("{}: {e}", rho_path.display()))?;
                let rho: serde_json::Value =
                    serde_json::from_str(&rho_text).map_err(|e| e.to_string())?;
                let c = &v["counts"];
                let l4_field_ms =
                    c["field_mul"].as_u64().unwrap_or(0) + c["field_sq"].as_u64().unwrap_or(0);
                let l4_group =
                    c["group_add"].as_u64().unwrap_or(0) + c["group_double"].as_u64().unwrap_or(0);
                let rho_group = rho["total_steps"].as_u64().unwrap_or(0)
                    + rho["table_adds"].as_u64().unwrap_or(0)
                    + rho["table_doubles"].as_u64().unwrap_or(0)
                    + rho["initial_start_adds"].as_u64().unwrap_or(0)
                    + rho["initial_start_doubles"].as_u64().unwrap_or(0)
                    + rho["restart_adds"].as_u64().unwrap_or(0)
                    + rho["restart_doubles"].as_u64().unwrap_or(0)
                    + rho["escape_doubles"].as_u64().unwrap_or(0)
                    + rho["collision_checks"].as_u64().unwrap_or(0);
                let ratio_group = if rho_group > 0 {
                    l4_group as f64 / rho_group as f64
                } else {
                    f64::NAN
                };
                println!(
                    "{} rep{} {}: status={} attempts={} L4_field_mul+sq={} L4_group={} rho_group={} group_ratio={:.3}",
                    fx.id, rep, profile,
                    v["status"].as_str().unwrap_or("?"),
                    v["attempts_used"].as_u64().unwrap_or(0),
                    l4_field_ms, l4_group, rho_group, ratio_group,
                );
                cells.push(serde_json::json!({
                    "fixture_id": fx.id, "p": fx.p, "replicate": rep, "profile": profile,
                    "status": v["status"], "attempts_used": v["attempts_used"],
                    "l4_field_mul_sq": l4_field_ms, "l4_group_ops": l4_group,
                    "rho_group_ops": rho_group, "rho_field_mul_sq": serde_json::Value::Null,
                    "group_ops_ratio_l4_over_rho": ratio_group,
                }));
            }
        }
    }
    // per-replicate OLS slopes across the rungs
    let mut slope_summary = serde_json::Map::new();
    for profile in ["balanced", "unequal"] {
        let mut pm = serde_json::Map::new();
        for metric in ["l4_field_mul_sq", "l4_group_ops", "rho_group_ops"] {
            // collect (log p, log cost) per replicate across rungs
            let mut per_rep: Vec<f64> = Vec::new();
            for rep in 0u8..3 {
                let mut xs = Vec::new();
                let mut ys = Vec::new();
                for (fid, p) in &rungs {
                    let cell = cells
                        .iter()
                        .find(|c| {
                            c["fixture_id"].as_str() == Some(fid)
                                && c["replicate"].as_u64() == Some(rep as u64)
                                && c["profile"].as_str() == Some(profile)
                        })
                        .ok_or("cell missing")?;
                    let cost = cell[metric].as_f64().ok_or("cost missing")?;
                    xs.push(p.ln());
                    ys.push(cost.ln());
                }
                let n = xs.len() as f64;
                let xbar = xs.iter().sum::<f64>() / n;
                let ybar = ys.iter().sum::<f64>() / n;
                let sxy: f64 = xs
                    .iter()
                    .zip(ys.iter())
                    .map(|(x, y)| (x - xbar) * (y - ybar))
                    .sum();
                let sxx: f64 = xs.iter().map(|x| (x - xbar) * (x - xbar)).sum();
                let slope = sxy / sxx;
                per_rep.push(slope);
            }
            let mean = per_rep.iter().sum::<f64>() / 3.0;
            let var = per_rep.iter().map(|s| (s - mean) * (s - mean)).sum::<f64>() / 2.0;
            let sd = var.sqrt();
            println!(
                "{profile} {metric}: per-rep slopes {} {mean:.3} sd {sd:.3}",
                per_rep
                    .iter()
                    .map(|s| format!("{s:.3}"))
                    .collect::<Vec<_>>()
                    .join(", ")
            );
            pm.insert(
                metric.to_string(),
                serde_json::json!({
                    "per_replicate": per_rep, "mean": mean, "sample_sd": sd,
                }),
            );
        }
        slope_summary.insert(profile.to_string(), serde_json::Value::Object(pm));
    }
    // kill rule: group-ops ratio < 1.0 on three consecutive sizes, per
    // (profile, replicate)
    let mut kill = serde_json::Map::new();
    for profile in ["balanced", "unequal"] {
        let mut fired = Vec::new();
        for rep in 0u8..3 {
            let mut below = 0usize;
            let mut triggered = false;
            for (fid, _) in &rungs {
                let cell = cells
                    .iter()
                    .find(|c| {
                        c["fixture_id"].as_str().unwrap_or_default() == *fid
                            && c["replicate"].as_u64() == Some(rep as u64)
                            && c["profile"].as_str().unwrap_or_default() == profile
                    })
                    .unwrap();
                let ratio = cell["group_ops_ratio_l4_over_rho"]
                    .as_f64()
                    .unwrap_or(f64::NAN);
                if ratio < 1.0 {
                    below += 1;
                    if below >= 3 {
                        triggered = true;
                    }
                } else {
                    below = 0;
                }
            }
            if triggered {
                fired.push(rep);
            }
        }
        println!("{profile}: kill rule (group-ops ratio < 1.0 on 3 consecutive sizes) fired on replicates {fired:?}");
        kill.insert(
            profile.to_string(),
            serde_json::json!({ "fired_replicates": fired }),
        );
    }
    let analysis = serde_json::json!({
        "schema": "exp-amo-l4/analysis/v1",
        "source_commit": git_head(),
        "records_dir": dir.display().to_string(),
        "note": "group-ops ratio is the only both-sided class: the repo rho reference exposes group-op counters only; L4 field mul+sq is one-sided and rho field work is null (declared gap, no cross-class conversion). Slopes are three-point log-log OLS per replicate, descriptive only.",
        "cells": cells,
        "slopes": serde_json::Value::Object(slope_summary),
        "kill_rule": serde_json::Value::Object(kill),
    });
    let out_path = dir.join("analysis.json");
    write_json(&out_path, &analysis)?;
    println!("analysis written to {}", out_path.display());
    Ok(())
}

/// EXP-AMO-L2B panel: the native non-F4 RR-divisor solver.
///
/// Per cell (P_toy + holdout H16 x seeds 0,1,2): whole-V native solve vs the
/// exhaustive oracle; per-part native solve vs Split4/Expanded4; charged cost
/// of the native arm vs the frozen break-even ceiling C_Split4*N_whole/N_part
/// and vs the F4 whole-V cost. Ladder rungs: native whole-V vs the exhaustive
/// oracle at the first base draw, with the frozen attempt loop (stop on the
/// first base carrying a verified informative relation).
fn run_rr_native(
    out: &PathBuf,
    degree: u32,
    budget_ms: u64,
    skip_rungs: bool,
) -> Result<(), String> {
    use crypto_lib::cryptanalysis::prime_fast::Pt;
    fs::create_dir_all(out).map_err(|e| e.to_string())?;
    let head = git_head();
    let mut fixtures: Vec<prj::Fixture> = toy_fixtures();
    fixtures.extend(rrn::holdout_fixtures());
    let mut all_pass = true;
    for fx in &fixtures {
        for replicate in 0u8..3 {
            let mut setup_led = prj::Ledger::default();
            let curve = prj::validate_fixture(fx, true, &mut setup_led)?;
            let g = curve.point(fx.g.0, fx.g.1);
            let q = curve.point(fx.q.0, fx.q.1);
            let base = prj::draw_base(&curve, g, q, 16, fx.id, replicate, 0, &mut setup_led)?;

            // -- native whole-V vs exhaustive oracle --
            let t0 = Instant::now();
            let mut nctr = rrn::NativeCounters::default();
            let mut solve_led = prj::Ledger::default();
            let (verified_wv, wv_roots) =
                rrn::native_solve_whole_v(&curve, &base, g, q, fx.r, &mut solve_led, &mut nctr);
            let native_whole_v_ms = t0.elapsed().as_secs_f64() * 1000.0;
            // exact scalar replay of a recovered relation: the first verified
            // informative root, recomputed from its labels and checked
            // against [d]G = Q from the fixture alone.
            let cell_replay = match wv_roots.iter().find(|d| {
                matches!(
                    d.class,
                    crypto_lib::cryptanalysis::aps_rr_divisor::RootClass::Verified {
                        informative: true
                    }
                )
            }) {
                Some(d) => {
                    let nb = (fx.r - d.b_label % fx.r) % fx.r;
                    let dinv = if nb == 0 {
                        0
                    } else {
                        crypto_lib::cryptanalysis::prime_fast::inv_mod_u64(nb, fx.r)
                    };
                    let d_rec = ((d.a_label as u128 * dinv as u128) % fx.r as u128) as u64;
                    let mut rled = prj::Ledger::default();
                    let mut rctx = prj::GroupCtx {
                        f: &curve.f,
                        a: curve.a,
                        led: &mut rled,
                    };
                    let identity = rctx.mul(g, d_rec) == Some(q);
                    let ok = d_rec == d.d && identity && nb != 0;
                    if !ok {
                        all_pass = false;
                    }
                    Some(serde_json::json!({
                        "x": d.x, "signs": d.signs,
                        "a_label": d.a_label, "b_label": d.b_label,
                        "d_solver": d.d, "d_recomputed": d_rec,
                        "d_matches": d_rec == d.d, "group_identity_ok": identity,
                        "passed": ok,
                    }))
                }
                None => None,
            };
            let mut oled = prj::Ledger::default();
            let oracle = prj::affine_oracle_all(&curve, &base, fx.r, &mut oled)?;
            let oracle_tuples: std::collections::HashSet<[usize; 4]> =
                oracle.iter().map(|o| o.idx).collect();
            let wv_parity = verified_wv == oracle_tuples;
            if !wv_parity {
                all_pass = false;
            }

            // -- native per-part vs Split4/Expanded4 (via toy_parity_case) --
            let toy_report = prj::toy_parity_case(
                fx,
                replicate,
                degree,
                Duration::from_millis(budget_ms),
                &mut prj::Ledger::default(),
            )?;
            let parts_idx: Vec<Vec<usize>> =
                (0..4).map(|pp| (pp * 4..pp * 4 + 4).collect()).collect();
            let mut nctr2 = rrn::NativeCounters::default();
            let mut led2 = prj::Ledger::default();
            let (verified_pp, _pp_roots) = rrn::native_solve_per_part(
                &curve, &base, &parts_idx, g, q, fx.r, &mut led2, &mut nctr2,
            );
            let split4_set: std::collections::HashSet<[usize; 4]> =
                toy_report.split4_verified_tuples.iter().copied().collect();
            let expanded4_set: std::collections::HashSet<[usize; 4]> = toy_report
                .expanded4_verified_tuples
                .iter()
                .copied()
                .collect();
            let pp_matches_split4 = verified_pp == split4_set;
            let pp_matches_expanded4 = verified_pp == expanded4_set;
            // Set equality only carries acceptance weight when both
            // comparators ran to completion; an incomplete Split4/Expanded4
            // report can match vacuously.
            let pp_comparable = toy_report.split4_complete && toy_report.expanded4_complete;
            if !pp_comparable || !pp_matches_split4 || !pp_matches_expanded4 {
                all_pass = false;
            }

            // -- charged cost + break-even ceiling --
            let c_native = solve_led.total_field_ops() + solve_led.total_group_ops();
            let c_split4 = toy_report.costs.split4.total_field_ops()
                + toy_report.costs.split4.total_group_ops()
                + toy_report.costs.split4_f4_field_mults;
            let c_expanded4 = toy_report.costs.expanded4.total_field_ops()
                + toy_report.costs.expanded4.total_group_ops()
                + toy_report.costs.expanded4_f4_field_mults;
            let n_whole = verified_wv.len() as u64;
            let n_part = verified_pp.len() as u64;
            // Descriptive floored ceiling, kept for continuity with the
            // 20261215 records; the gate itself compares exactly (audit
            // 2026-12-16: do not floor a rational ceiling before a strict
            // comparison).
            let ceiling = if n_part > 0 {
                (c_split4 as u128 * n_whole as u128 / n_part as u128).min(u64::MAX as u128) as u64
            } else {
                u64::MAX
            };
            // Exact gate: c_native < C_Split4*N_whole/N_part cross-multiplied
            // in u128, no flooring. Zero denominators are labelled
            // separately and never pass.
            let (gate_case, gate_lhs, gate_rhs): (&str, Option<u128>, Option<u128>) = if n_part == 0
            {
                ("no_part_relations", None, None)
            } else if n_whole == 0 {
                ("no_whole_relations", None, None)
            } else {
                (
                    "cross_product",
                    Some(c_native as u128 * n_part as u128),
                    Some(c_split4 as u128 * n_whole as u128),
                )
            };
            let cross_pass = match (gate_lhs, gate_rhs) {
                (Some(lhs), Some(rhs)) => lhs < rhs,
                _ => false,
            };
            // Any root-finder fallback leaves part of the native arm
            // uncharged, so the comparison would run against an incomplete
            // ledger: the gate fails and the cell fails acceptance.
            let fallback_whole = nctr.rootfind_fallback;
            let fallback_part = nctr2.rootfind_fallback;
            let ledger_complete = fallback_whole == 0 && fallback_part == 0;
            let cost_gate = cross_pass && ledger_complete;
            if !cost_gate {
                all_pass = false;
            }
            // Reachable-gcd diagnostic: on the valid domain every actual
            // link gcd has degree 0 or 2; a higher degree is a
            // domain/arithmetic fault and fails acceptance.
            let gcd_fault = nctr.gcd_degree_gt2 + nctr2.gcd_degree_gt2 > 0;
            if gcd_fault {
                all_pass = false;
            }

            // F4 whole-V comparator cost (the stopped L2 formulation)
            let l2 = rr::l2_parity_case(
                fx,
                replicate,
                degree,
                Duration::from_millis(budget_ms),
                &mut prj::Ledger::default(),
            )?;
            let c_l2_f4 = l2.costs.l2_full.total_field_ops()
                + l2.costs.l2_full.total_group_ops()
                + l2.costs.f4_full.field_multiplications;

            let record = serde_json::json!({
                "schema": "exp-amo-l2b/cell/v1",
                "source_commit": head,
                "fixture_id": fx.id,
                "replicate": replicate,
                "base_points": base.len(),
                "whole_v": {
                    "parity": wv_parity,
                    "verified_tuples": verified_wv.len(),
                    "oracle_tuples": oracle_tuples.len(),
                    "native_ms": native_whole_v_ms,
                    "counters": nctr,
                    "ledger": solve_led,
                },
                "per_part": {
                    "matches_split4": pp_matches_split4,
                    "matches_expanded4": pp_matches_expanded4,
                    "split4_complete": toy_report.split4_complete,
                    "expanded4_complete": toy_report.expanded4_complete,
                    "comparable": pp_comparable,
                    "verified_tuples": verified_pp.len(),
                    "split4_tuples": split4_set.len(),
                    "expanded4_tuples": expanded4_set.len(),
                    "counters": nctr2,
                    "ledger": led2,
                },
                "costs": {
                    "c_native_whole_v": c_native,
                    "c_split4": c_split4,
                    "c_expanded4": c_expanded4,
                    "c_l2_f4_whole_v": c_l2_f4,
                    "n_whole": n_whole,
                    "n_part": n_part,
                    "break_even_ceiling_floored": ceiling,
                    "gate_case": gate_case,
                    "gate_cross_product_lhs": gate_lhs,
                    "gate_cross_product_rhs": gate_rhs,
                    "rootfind_fallback_whole_v": fallback_whole,
                    "rootfind_fallback_per_part": fallback_part,
                    "gcd_degree_gt2_whole_v": nctr.gcd_degree_gt2,
                    "gcd_degree_gt2_per_part": nctr2.gcd_degree_gt2,
                    "cost_gate_pass": cost_gate,
                    "note": "C_native = whole-V native ledger field+group ops (includes the decode_root link-eval charging). Gate: exact cross-product c_native*N_part < C_Split4*N_whole in u128 (gate_case labels zero denominators, which never pass); any rootfind fallback (uncharged work) fails the gate. Descriptive floored ceiling kept for continuity with 20261215 records.",
                },
                "l2_parity_verdict": l2.verdict,
                "recovered_relation_replayed": cell_replay,
            });
            let path = out.join(format!("rr_native_{}_rep{}.json", fx.id, replicate));
            write_json(&path, &record)?;
            println!(
                "L2B {} rep{}: wv_parity={} ({}/{}) per_part match_split4={} match_expanded4={} | C_native={} ceiling={} gate={} | C_Split4={} C_F4={} fallback={}",
                fx.id, replicate, wv_parity, verified_wv.len(), oracle_tuples.len(),
                pp_matches_split4, pp_matches_expanded4,
                c_native, ceiling, cost_gate, c_split4, c_l2_f4, nctr.rootfind_fallback,
            );
            if !cost_gate {
                println!(
                    "  L2B {} rep{}: COST GATE FAILED (c_native={} >= ceiling={})",
                    fx.id, replicate, c_native, ceiling
                );
            }
        }
    }

    // -- ladder rungs: native whole-V vs oracle, frozen attempt loop --
    if !skip_rungs {
        for fx in ladder_fixtures() {
            let mut led = prj::Ledger::default();
            let curve = prj::validate_fixture(&fx, false, &mut led)?;
            let g = curve.point(fx.g.0, fx.g.1);
            for replicate in 0u8..3 {
                // target Q = [d]G from the frozen target-selection stream
                let d = prj::target_scalar(fx.id, replicate, fx.r);
                let q: Pt = {
                    let mut qled = prj::Ledger::default();
                    let mut ctx = prj::GroupCtx {
                        f: &curve.f,
                        a: curve.a,
                        led: &mut qled,
                    };
                    ctx.mul(g, d).ok_or("target construction failed")?
                };
                let s = prj::ladder_base_size(fx.r) as usize;
                let mut attempt = 0u64;
                let mut found = false;
                let mut replayed: Vec<serde_json::Value> = Vec::new();
                let mut parity_checked = false;
                let mut parity_ok = None as Option<bool>;
                let t_start = Instant::now();
                let mut total_field = 0u64;
                let mut total_group = 0u64;
                let mut subsets = 0u64;
                let mut total_fallback = 0u64;
                let mut total_gcd_fault = 0u64;
                let mut attempts: Vec<serde_json::Value> = Vec::new();
                while attempt < prj::LADDER_CAP {
                    let mut led_a = prj::Ledger::default();
                    let base = prj::draw_base(
                        &curve,
                        g,
                        q,
                        s,
                        fx.id,
                        replicate,
                        attempt as u32,
                        &mut led_a,
                    )?;
                    let mut nctr = rrn::NativeCounters::default();
                    let (verified, roots) =
                        rrn::native_solve_whole_v(&curve, &base, g, q, fx.r, &mut led_a, &mut nctr);
                    total_field += led_a.total_field_ops();
                    total_group += led_a.total_group_ops();
                    subsets += nctr.subsets_enumerated;
                    total_fallback += nctr.rootfind_fallback;
                    total_gcd_fault += nctr.gcd_degree_gt2;
                    // oracle parity at the first base draw of each rung
                    if !parity_checked {
                        parity_checked = true;
                        let mut oled = prj::Ledger::default();
                        let oracle = prj::affine_oracle_all(&curve, &base, fx.r, &mut oled)?;
                        let oracle_tuples: std::collections::HashSet<[usize; 4]> =
                            oracle.iter().map(|o| o.idx).collect();
                        parity_ok = Some(verified == oracle_tuples);
                        if verified != oracle_tuples {
                            all_pass = false;
                        }
                    }
                    // Per-attempt receipt: keep the fallback totals and the
                    // reachable-gcd fault flag instead of discarding them in
                    // the summary (audit 2026-12-16).
                    attempts.push(serde_json::json!({
                        "attempt": attempt,
                        "field_ops": led_a.total_field_ops(),
                        "group_ops": led_a.total_group_ops(),
                        "subsets_enumerated": nctr.subsets_enumerated,
                        "rootfind_fallback": nctr.rootfind_fallback,
                        "gcd_degree_gt2": nctr.gcd_degree_gt2,
                        "oracle_parity_first_base": parity_ok,
                        "informative_found": roots.iter().any(|d| matches!(
                            d.class,
                            crypto_lib::cryptanalysis::aps_rr_divisor::RootClass::Verified { informative: true }
                        )),
                    }));
                    // stop on the first verified informative relation,
                    // capturing every informative verified relation of the
                    // successful base for the scalar replay.
                    let informative: Vec<&crypto_lib::cryptanalysis::aps_rr_divisor::DecodedRoot> =
                        roots.iter()
                            .filter(|d| matches!(
                                d.class,
                                crypto_lib::cryptanalysis::aps_rr_divisor::RootClass::Verified { informative: true }
                            ))
                            .collect();
                    if !informative.is_empty() {
                        found = true;
                        // replay each recovered relation: recompute
                        // d' = A*(-B)^-1 mod r from the labels, check it
                        // against the solver's d and [d']G = Q from the
                        // fixture alone.
                        for d in &informative {
                            let nb = (fx.r - d.b_label % fx.r) % fx.r;
                            let dinv = if nb == 0 {
                                0
                            } else {
                                crypto_lib::cryptanalysis::prime_fast::inv_mod_u64(nb, fx.r)
                            };
                            let d_rec = ((d.a_label as u128 * dinv as u128) % fx.r as u128) as u64;
                            let mut rled = prj::Ledger::default();
                            let mut rctx = prj::GroupCtx {
                                f: &curve.f,
                                a: curve.a,
                                led: &mut rled,
                            };
                            let identity = rctx.mul(g, d_rec) == Some(q);
                            let ok = d_rec == d.d && identity && nb != 0;
                            replayed.push(serde_json::json!({
                                "x": d.x, "signs": d.signs,
                                "a_label": d.a_label, "b_label": d.b_label,
                                "d_solver": d.d, "d_recomputed": d_rec,
                                "d_matches": d_rec == d.d, "group_identity_ok": identity,
                                "passed": ok,
                            }));
                            if !ok {
                                all_pass = false;
                            }
                        }
                        break;
                    }
                    attempt += 1;
                }
                let attempts_used = if found { attempt + 1 } else { prj::LADDER_CAP };
                let wall_ms = t_start.elapsed().as_secs_f64() * 1000.0;
                let record = serde_json::json!({
                    "schema": "exp-amo-l2b/rung/v1",
                    "source_commit": head,
                    "fixture_id": fx.id,
                    "replicate": replicate,
                    "base_size": s,
                    "attempts_used": attempts_used,
                    "found_informative": found,
                    "oracle_parity_first_base": parity_ok,
                    "total_field_ops": total_field,
                    "total_group_ops": total_group,
                    "subsets_enumerated": subsets,
                    "rootfind_fallback_total": total_fallback,
                    "gcd_degree_gt2_total": total_gcd_fault,
                    "attempts": attempts,
                    "wall_ms": wall_ms,
                    "recovered_relations_replayed": replayed,
                });
                let path = out.join(format!("rr_native_rung_{}_rep{}.json", fx.id, replicate));
                write_json(&path, &record)?;
                println!(
                    "L2B rung {} rep{}: attempts={} found={} parity={:?} field={} group={} subsets={} fallback={} wall_ms={:.0}",
                    fx.id, replicate, attempts_used, found, parity_ok, total_field, total_group, subsets, total_fallback, wall_ms,
                );
                if !found {
                    all_pass = false;
                }
                if total_fallback > 0 || total_gcd_fault > 0 {
                    // uncharged fallback work or a reachable-gcd fault makes
                    // the rung's accounting incomplete: fail acceptance
                    println!(
                        "  L2B rung {} rep{}: ACCOUNTING INCOMPLETE (fallback={} gcd_fault={})",
                        fx.id, replicate, total_fallback, total_gcd_fault,
                    );
                    all_pass = false;
                }
            }
        }
    }

    if !all_pass {
        return Err("L2B parity/cost failure; see records".into());
    }
    Ok(())
}

fn main() {
    let args = Args::parse();
    let result = match args.command {
        Command::ToyParity {
            out,
            degree,
            budget_ms,
        } => run_toy_parity(&out, degree, budget_ms),
        Command::Ladder { out } => run_ladder(&out),
        Command::Replay { dir } => run_replay(&dir),
        Command::Analyse { dir } => run_analyse(&dir),
        Command::RrNative {
            out,
            degree,
            budget_ms,
            skip_rungs,
        } => run_rr_native(&out, degree, budget_ms, skip_rungs),
        Command::All { out } => run_toy_parity(&out, 24, 60000).and_then(|()| run_ladder(&out)),
    };
    if let Err(e) = result {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}

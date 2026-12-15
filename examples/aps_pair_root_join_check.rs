//! EXP-AMO-L4 driver: APS `m=4` split-`S_3` pair-root hash join.
//!
//! Toy parity panel (`P_toy` × seeds 0,1,2) and the charged ladder panel
//! (`P_ladder` × seeds 0,1,2 × balanced/unequal profiles) with the matched
//! negation-folded rho reference. Every case writes one JSON record with the
//! complete ledger; the protocol run record is appended separately.
//!
//! No PCC claim, leaderboard row or speed claim is produced here. All numbers
//! are `[pcc:unverified]`.
use std::{fs, path::PathBuf, time::Duration};

use clap::{Parser, Subcommand};
use crypto_lib::cryptanalysis::{
    aps_pair_root_join as prj, aps_rr_divisor as rr,
};
use crypto_lib::cryptanalysis::aps_pair_root_join::{ladder_fixtures, toy_fixtures};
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
    fs::write(path, serde_json::to_vec_pretty(value).map_err(|e| e.to_string())?)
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
            let (_decoded, per_part, stats, _solve_led) =
                rr::l2_per_part_solve(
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
                let record = prj::ladder_case(
                    &curve, g, q, fx.id, replicate, unequal, &mut led,
                )?;
                let path =
                    out.join(format!("ladder_{}_rep{}_{}.json", fx.id, replicate, profile));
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

fn main() {
    let args = Args::parse();
    let result = match args.command {
        Command::ToyParity { out, degree, budget_ms } => run_toy_parity(&out, degree, budget_ms),
        Command::Ladder { out } => run_ladder(&out),
        Command::All { out } => {
            run_toy_parity(&out, 24, 60000).and_then(|()| run_ladder(&out))
        }
    };
    if let Err(e) = result {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}

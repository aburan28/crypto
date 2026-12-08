//! Frozen development runner for pair-compressed incremental Kummer SAT.

#[allow(dead_code, clippy::needless_range_loop)]
#[path = "../../../../../src/cryptanalysis/sat.rs"]
mod sat;

use prime31_selector_sat::panel::{prime31_weighted_relation, PanelTarget};
use prime31_selector_sat::{PairParametricEncoding, RelationSpec};
use sat::{parse_dimacs_xor, SolveResult, Solver, SolverStats};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::env;
use std::fs;
use std::time::{Duration, Instant};

const REPORT_SCHEMA: &str = "prime31.kummer-pair-incremental-run/v1";

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Arm {
    IncrementalForward,
    IncrementalReverse,
    FreshAssumptions,
    FreshUnits,
}

impl Arm {
    fn parse(value: &str) -> Result<Self, String> {
        match value {
            "incremental-forward" => Ok(Self::IncrementalForward),
            "incremental-reverse" => Ok(Self::IncrementalReverse),
            "fresh-assumptions" => Ok(Self::FreshAssumptions),
            "fresh-units" => Ok(Self::FreshUnits),
            _ => Err(format!("unknown arm {value:?}")),
        }
    }

    fn name(self) -> &'static str {
        match self {
            Self::IncrementalForward => "incremental-forward",
            Self::IncrementalReverse => "incremental-reverse",
            Self::FreshAssumptions => "fresh-assumptions",
            Self::FreshUnits => "fresh-units",
        }
    }

    fn incremental(self) -> bool {
        matches!(self, Self::IncrementalForward | Self::IncrementalReverse)
    }
}

#[derive(Clone)]
struct QueryTarget {
    kind: &'static str,
    index: usize,
    relation: RelationSpec,
}

struct SolveContext<'a> {
    timeout_seconds: u64,
    conflict_request: u64,
    formula_sha256: &'a str,
    parse_ns: u128,
}

fn sha256(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

fn peak_rss_bytes() -> Option<u64> {
    fs::read_to_string("/proc/self/status")
        .ok()?
        .lines()
        .find_map(|line| line.strip_prefix("VmHWM:"))?
        .split_whitespace()
        .next()?
        .parse::<u64>()
        .ok()?
        .checked_mul(1024)
}

fn stats_json(stats: SolverStats, charged_word_ops: u64) -> Value {
    json!({
        "arena_reclamations":stats.arena_reclamations,
        "arena_reclaimed_words":stats.arena_reclaimed_words,
        "decisions":stats.decisions,
        "conflicts":stats.conflicts,
        "restarts":stats.restarts,
        "propagations":stats.propagations,
        "xor_passes":stats.xor_passes,
        "xor_propagations":stats.xor_propagations,
        "xor_conflicts":stats.xor_conflicts,
        "xor_repivots":stats.xor_repivots,
        "xor_decided_skips":stats.xor_decided_skips,
        "learnt_clauses":stats.learnt_clauses,
        "xor_row_ops":stats.xor_row_ops,
        "xor_row_scans":stats.xor_row_scans,
        "xor_word_updates":stats.xor_word_updates,
        "xor_support_visits":stats.xor_support_visits,
        "xor_reason_lits":stats.xor_reason_lits,
        "clause_visits":stats.clause_visits,
        "clause_lit_visits":stats.clause_lit_visits,
        "analyze_lit_visits":stats.analyze_lit_visits,
        "learnt_lits_raw":stats.learnt_lits_raw,
        "learnt_lits_kept":stats.learnt_lits_kept,
        "ns_propagate_clauses":stats.ns_propagate_clauses.to_string(),
        "ns_propagate_xors":stats.ns_propagate_xors.to_string(),
        "ns_analyze":stats.ns_analyze.to_string(),
        "ns_minimize":stats.ns_minimize.to_string(),
        "ns_reduce_db":stats.ns_reduce_db.to_string(),
        "conflict_level_sum":stats.conflict_level_sum,
        "max_level":stats.max_level,
        "native_charged_word_ops":charged_word_ops
    })
}

fn target_panel(base_size: usize, reverse: bool) -> Result<Vec<QueryTarget>, String> {
    let mut planted = Vec::new();
    for index in 0..32 {
        let Ok(relation) = prime31_weighted_relation(base_size, PanelTarget::Planted(index)) else {
            continue;
        };
        relation.validate().map_err(|error| error.to_string())?;
        planted.push(QueryTarget {
            kind: "planted",
            index,
            relation,
        });
        if planted.len() == 4 {
            break;
        }
    }
    if planted.len() != 4 {
        return Err(format!(
            "found {} finite valid planted targets; expected four",
            planted.len()
        ));
    }
    if reverse {
        planted.reverse();
    }
    planted.push(QueryTarget {
        kind: "natural",
        index: 0,
        relation: prime31_weighted_relation(base_size, PanelTarget::Natural(0))?,
    });
    Ok(planted)
}

fn configured_solver(
    formula: &str,
    encoding: &PairParametricEncoding,
) -> Result<(Solver, u128), String> {
    let started = Instant::now();
    let mut solver = parse_dimacs_xor(formula)?;
    solver.set_branch_priority(encoding.semantic_variable_ids());
    Ok((solver, started.elapsed().as_nanos()))
}

fn solve_one(
    solver: &mut Solver,
    encoding: &PairParametricEncoding,
    target: &QueryTarget,
    assumptions: &[i32],
    context: &SolveContext<'_>,
) -> Result<Value, String> {
    let before_stats = solver.stats;
    let before_word_ops = solver.word_ops();
    let before_assumption_decisions = solver.assumption_decisions();
    let before_clauses = solver.n_clauses();
    solver.deadline = Some(Instant::now() + Duration::from_secs(context.timeout_seconds));
    solver.conflict_budget = solver.conflicts().saturating_add(context.conflict_request);
    let solve_started = Instant::now();
    let outcome = solver.solve_with_assumptions(assumptions);
    let solve_ns = solve_started.elapsed().as_nanos();
    let delta = solver.stats.since(&before_stats);
    let delta_word_ops = solver.word_ops().saturating_sub(before_word_ops);
    let assumption_decisions = solver
        .assumption_decisions()
        .saturating_sub(before_assumption_decisions);
    let status = match outcome {
        SolveResult::Sat => "sat",
        SolveResult::Unsat => "unsat",
        SolveResult::Unknown => "unknown",
    };
    let (model_formula_replay, recovery) = if outcome == SolveResult::Sat {
        let model = solver.model();
        if !solver.check_original_assignment(&model) {
            return Err("SAT model fails independent original-formula replay".into());
        }
        let recovery = encoding.decode_native_model(&target.relation, &model)?;
        (true, Some(recovery))
    } else {
        (false, None)
    };
    let cumulative_word_ops = solver.word_ops();
    Ok(json!({
        "kind":target.kind,
        "index":target.index,
        "case_id":target.relation.case_id,
        "public_target":target.relation.target,
        "formula_sha256":context.formula_sha256,
        "assumption_literals":assumptions.len(),
        "assumption_decisions":assumption_decisions,
        "status":status,
        "model_formula_replay":model_formula_replay,
        "recovery":recovery,
        "parse_ns":context.parse_ns.to_string(),
        "solve_ns":solve_ns.to_string(),
        "delta":stats_json(delta, delta_word_ops),
        "cumulative":stats_json(solver.stats, cumulative_word_ops),
        "stored_clauses_before":before_clauses,
        "stored_clauses_after":solver.n_clauses(),
        "storage_after":solver.storage_inventory(),
        "peak_rss_bytes_at_end":peak_rss_bytes()
    }))
}

fn main() -> Result<(), String> {
    let arguments = env::args().skip(1).collect::<Vec<_>>();
    if arguments.len() != 6 {
        return Err(
            "usage: prime31_pair_incremental <B> <incremental-forward|incremental-reverse|fresh-assumptions|fresh-units> <report.json> <timeout-seconds> <conflict-request> <source-commit>"
                .into(),
        );
    }
    let base_size = arguments[0]
        .parse::<usize>()
        .map_err(|_| format!("invalid base size {:?}", arguments[0]))?;
    if ![2, 3, 4, 6, 8].contains(&base_size) {
        return Err("runner admits only frozen development sizes B2/B3/B4/B6/B8".into());
    }
    let arm = Arm::parse(&arguments[1])?;
    let timeout_seconds = arguments[3]
        .parse::<u64>()
        .map_err(|_| format!("invalid timeout {:?}", arguments[3]))?;
    let conflict_request = arguments[4]
        .parse::<u64>()
        .map_err(|_| format!("invalid conflict request {:?}", arguments[4]))?;
    if timeout_seconds == 0 || conflict_request == 0 {
        return Err("timeout and conflict request must be positive".into());
    }
    let source_commit = &arguments[5];
    if source_commit.len() != 40 || !source_commit.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err("source commit must be a 40-hex Git object ID".into());
    }

    let build_started = Instant::now();
    let template = prime31_weighted_relation(base_size, PanelTarget::Natural(0))?;
    let encoding = PairParametricEncoding::from_relation(&template)?;
    let formula = encoding.to_cnf_xor();
    let build_ns = build_started.elapsed().as_nanos();
    let formula_sha256 = sha256(formula.as_bytes());
    let reverse = arm == Arm::IncrementalReverse;
    let targets = target_panel(base_size, reverse)?;
    let mut queries = Vec::new();
    let mut parse_ns_total = 0u128;

    if arm.incremental() {
        let (mut solver, parse_ns) = configured_solver(&formula, &encoding)?;
        parse_ns_total += parse_ns;
        for target in &targets {
            let assumptions = encoding
                .target_assumptions(&target.relation)?
                .into_iter()
                .map(|literal| i32::try_from(literal).expect("31-bit DIMACS literal"))
                .collect::<Vec<_>>();
            let row = solve_one(
                &mut solver,
                &encoding,
                target,
                &assumptions,
                &SolveContext {
                    timeout_seconds,
                    conflict_request,
                    formula_sha256: &formula_sha256,
                    parse_ns,
                },
            )?;
            let stop = row["status"] == "unknown" && target.kind == "planted";
            queries.push(row);
            if stop {
                break;
            }
        }
    } else {
        for target in &targets {
            let (query_formula, assumptions) = if arm == Arm::FreshUnits {
                (
                    encoding.to_cnf_xor_with_target_units(&target.relation)?,
                    Vec::new(),
                )
            } else {
                (
                    formula.clone(),
                    encoding
                        .target_assumptions(&target.relation)?
                        .into_iter()
                        .map(|literal| i32::try_from(literal).expect("31-bit DIMACS literal"))
                        .collect::<Vec<_>>(),
                )
            };
            let query_formula_sha256 = sha256(query_formula.as_bytes());
            let (mut solver, parse_ns) = configured_solver(&query_formula, &encoding)?;
            parse_ns_total += parse_ns;
            let row = solve_one(
                &mut solver,
                &encoding,
                target,
                &assumptions,
                &SolveContext {
                    timeout_seconds,
                    conflict_request,
                    formula_sha256: &query_formula_sha256,
                    parse_ns,
                },
            )?;
            let stop = row["status"] == "unknown" && target.kind == "planted";
            queries.push(row);
            if stop {
                break;
            }
        }
    }

    let report = json!({
        "schema":REPORT_SCHEMA,
        "source_commit":source_commit,
        "base_size":base_size,
        "arm":arm.name(),
        "solver":"crypto_lib::cryptanalysis::sat (source-linked)",
        "formula_kind":"cnf_xor",
        "formula_sha256":formula_sha256,
        "formula_bytes":formula.len(),
        "encoding":encoding.statistics(),
        "build_ns":build_ns.to_string(),
        "parse_ns_total":parse_ns_total.to_string(),
        "timeout_seconds_per_query":timeout_seconds,
        "conflict_request_per_query":conflict_request,
        "threads":1,
        "query_count_executed":queries.len(),
        "queries":queries,
        "forbidden":{
            "secret_scalars_consumed":0,
            "witness_indices_or_signs_consumed_by_solver":0,
            "four_slot_entries":0,
            "half_table_entries":0,
            "complete_selector_assignments_enumerated_by_solver":0,
            "grader_records_consumed_after_target_extraction":0
        },
        "peak_rss_bytes_at_end":peak_rss_bytes(),
        "pcc":"unverified"
    });
    let mut bytes = serde_json::to_vec_pretty(&report).map_err(|error| error.to_string())?;
    bytes.push(b'\n');
    fs::write(&arguments[2], bytes)
        .map_err(|error| format!("write report {}: {error}", arguments[2]))?;
    println!("{} B{} {} queries", arm.name(), base_size, queries.len());
    Ok(())
}

#[cfg(test)]
mod runner_tests {
    use super::*;

    #[test]
    fn frozen_target_orders_are_deterministic_and_leave_natural_last() {
        let forward = target_panel(2, false).unwrap();
        let reverse = target_panel(2, true).unwrap();
        assert_eq!(forward.len(), 5);
        assert_eq!(reverse.len(), 5);
        assert_eq!(forward[4].kind, "natural");
        assert_eq!(reverse[4].kind, "natural");
        assert_eq!(forward[4].relation.target, reverse[4].relation.target);
        assert_eq!(
            forward[..4]
                .iter()
                .rev()
                .map(|target| target.index)
                .collect::<Vec<_>>(),
            reverse[..4]
                .iter()
                .map(|target| target.index)
                .collect::<Vec<_>>()
        );
    }
}

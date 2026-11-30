//! CryptoMiniSat 5.8.0-rust1 control for pair-compressed incremental Kummer SAT.

use cryptominisat::{Lbool, Lit, Solver};
use prime31_selector_sat::panel::{prime31_weighted_relation, PanelTarget};
use prime31_selector_sat::{PairParametricEncoding, RelationSpec};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::env;
use std::fs;
use std::time::Instant;

const REPORT_SCHEMA: &str = "prime31.kummer-pair-cms-run/v1";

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

struct Instance {
    variables: usize,
    clauses: Vec<Vec<i32>>,
    xors: Vec<Vec<i32>>,
    empty_clause: bool,
}

struct Limits {
    timeout_seconds: u64,
    conflict_request: i64,
}

fn sha256(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

fn peak_rss_bytes() -> Option<u64> {
    // SAFETY: rusage is plain old data and getrusage initializes it.
    let mut usage: libc::rusage = unsafe { std::mem::zeroed() };
    if unsafe { libc::getrusage(libc::RUSAGE_SELF, &mut usage) } != 0 {
        return None;
    }
    u64::try_from(usage.ru_maxrss).ok()?.checked_mul(1024)
}

fn parse_dimacs_xor(text: &str) -> Result<Instance, String> {
    let mut variables = None;
    let mut clauses = Vec::new();
    let mut xors = Vec::new();
    let mut empty_clause = false;
    for (line_number, line) in text.lines().map(str::trim).enumerate() {
        if line.is_empty() || line.starts_with('c') {
            continue;
        }
        if line.starts_with("p ") {
            let fields = line.split_whitespace().collect::<Vec<_>>();
            if fields.len() != 4 || fields[1] != "cnf" {
                return Err(format!("malformed header on line {}", line_number + 1));
            }
            variables = Some(
                fields[2]
                    .parse::<usize>()
                    .map_err(|_| "invalid variable count")?,
            );
            continue;
        }
        let (is_xor, body) = if let Some(body) = line.strip_prefix('x') {
            (true, body)
        } else {
            (false, line)
        };
        let mut literals = Vec::new();
        for token in body.split_whitespace() {
            let literal = token
                .parse::<i32>()
                .map_err(|_| format!("invalid literal on line {}", line_number + 1))?;
            if literal == 0 {
                break;
            }
            literals.push(literal);
        }
        if is_xor {
            if literals.is_empty() {
                return Err("empty XOR row is not admitted".into());
            }
            xors.push(literals);
        } else if literals.is_empty() {
            empty_clause = true;
        } else {
            clauses.push(literals);
        }
    }
    Ok(Instance {
        variables: variables.ok_or_else(|| "missing DIMACS header".to_owned())?,
        clauses,
        xors,
        empty_clause,
    })
}

fn cms_literal(literal: i32) -> Lit {
    Lit::new(literal.unsigned_abs() - 1, literal < 0).expect("DIMACS literal in range")
}

fn install(instance: &Instance) -> Solver {
    let mut solver = Solver::new();
    solver.set_num_threads(1);
    solver.new_vars(instance.variables);
    if instance.empty_clause {
        solver.add_clause(&[]);
    }
    for clause in &instance.clauses {
        let literals = clause.iter().copied().map(cms_literal).collect::<Vec<_>>();
        solver.add_clause(&literals);
    }
    for row in &instance.xors {
        let literals = row.iter().copied().map(cms_literal).collect::<Vec<_>>();
        solver.add_xor_literal_clause(&literals, true);
    }
    solver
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
        return Err("did not find four finite planted targets".into());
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

fn model_bits(solver: &Solver, variables: usize) -> Result<Vec<bool>, String> {
    let model = solver.get_model();
    if model.len() < variables {
        return Err(format!(
            "CryptoMiniSat model has {} variables; expected {variables}",
            model.len()
        ));
    }
    model
        .iter()
        .take(variables)
        .map(|value| match value {
            Lbool::True => Ok(true),
            Lbool::False => Ok(false),
            Lbool::Undef => Err("CryptoMiniSat model contains an undefined value".to_owned()),
        })
        .collect()
}

fn solve_one(
    solver: &mut Solver,
    encoding: &PairParametricEncoding,
    target: &QueryTarget,
    assumptions: &[i32],
    limits: &Limits,
    formula_sha256: &str,
) -> Result<Value, String> {
    let before_conflicts = solver.sum_conflicts();
    let before_decisions = solver.sum_decisions();
    let before_propagations = solver.sum_propagations();
    solver.set_max_time(limits.timeout_seconds as f64);
    solver.set_max_confl(limits.conflict_request);
    let cms_assumptions = assumptions
        .iter()
        .copied()
        .map(cms_literal)
        .collect::<Vec<_>>();
    let started = Instant::now();
    let outcome = solver.solve_with_assumptions(&cms_assumptions);
    let solve_ns = started.elapsed().as_nanos();
    let status = match outcome {
        Lbool::True => "sat",
        Lbool::False => "unsat",
        Lbool::Undef => "unknown",
    };
    let recovery = if outcome == Lbool::True {
        let model = model_bits(solver, encoding.statistics().boolean_variables as usize)?;
        Some(encoding.decode_native_model(&target.relation, &model)?)
    } else {
        None
    };
    Ok(json!({
        "kind":target.kind,
        "index":target.index,
        "case_id":target.relation.case_id,
        "public_target":target.relation.target,
        "formula_sha256":formula_sha256,
        "assumption_literals":assumptions.len(),
        "status":status,
        "recovery":recovery,
        "solve_ns":solve_ns.to_string(),
        "delta":{
            "conflicts":solver.sum_conflicts().saturating_sub(before_conflicts),
            "decisions":solver.sum_decisions().saturating_sub(before_decisions),
            "propagations":solver.sum_propagations().saturating_sub(before_propagations)
        },
        "cumulative":{
            "conflicts":solver.sum_conflicts(),
            "decisions":solver.sum_decisions(),
            "propagations":solver.sum_propagations()
        },
        "missing_counters":{
            "charged_word_ops":"CryptoMiniSat 5.8.0-rust1 API does not expose a matched word-operation counter",
            "retained_learned_bytes":"CryptoMiniSat 5.8.0-rust1 API does not expose learned-database storage"
        },
        "peak_rss_bytes_at_end":peak_rss_bytes()
    }))
}

fn main() -> Result<(), String> {
    let arguments = env::args().skip(1).collect::<Vec<_>>();
    if arguments.len() != 6 {
        return Err(
            "usage: prime31-pair-cms-runner <B> <arm> <report.json> <timeout-seconds> <conflict-request> <source-commit>"
                .into(),
        );
    }
    let base_size = arguments[0]
        .parse::<usize>()
        .map_err(|_| "invalid base size")?;
    if ![2, 3, 4, 6, 8].contains(&base_size) {
        return Err("runner admits only frozen development sizes".into());
    }
    let arm = Arm::parse(&arguments[1])?;
    let limits = Limits {
        timeout_seconds: arguments[3].parse::<u64>().map_err(|_| "invalid timeout")?,
        conflict_request: arguments[4]
            .parse::<i64>()
            .map_err(|_| "invalid conflict request")?,
    };
    if limits.timeout_seconds == 0 || limits.conflict_request <= 0 {
        return Err("limits must be positive".into());
    }
    let source_commit = &arguments[5];
    if source_commit.len() != 40 || !source_commit.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err("source commit must be 40 hexadecimal characters".into());
    }

    let build_started = Instant::now();
    let template = prime31_weighted_relation(base_size, PanelTarget::Natural(0))?;
    let encoding = PairParametricEncoding::from_relation(&template)?;
    let formula = encoding.to_cnf_xor();
    let formula_sha256 = sha256(formula.as_bytes());
    let build_ns = build_started.elapsed().as_nanos();
    let targets = target_panel(base_size, arm == Arm::IncrementalReverse)?;
    let mut rows = Vec::new();
    let mut install_ns_total = 0u128;

    if arm.incremental() {
        let instance = parse_dimacs_xor(&formula)?;
        let install_started = Instant::now();
        let mut solver = install(&instance);
        install_ns_total += install_started.elapsed().as_nanos();
        for target in &targets {
            let assumptions = encoding
                .target_assumptions(&target.relation)?
                .into_iter()
                .map(|literal| i32::try_from(literal).expect("31-bit literal"))
                .collect::<Vec<_>>();
            let row = solve_one(
                &mut solver,
                &encoding,
                target,
                &assumptions,
                &limits,
                &formula_sha256,
            )?;
            let stop = row["status"] == "unknown" && target.kind == "planted";
            rows.push(row);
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
                        .map(|literal| i32::try_from(literal).expect("31-bit literal"))
                        .collect::<Vec<_>>(),
                )
            };
            let query_sha256 = sha256(query_formula.as_bytes());
            let instance = parse_dimacs_xor(&query_formula)?;
            let install_started = Instant::now();
            let mut solver = install(&instance);
            install_ns_total += install_started.elapsed().as_nanos();
            let row = solve_one(
                &mut solver,
                &encoding,
                target,
                &assumptions,
                &limits,
                &query_sha256,
            )?;
            let stop = row["status"] == "unknown" && target.kind == "planted";
            rows.push(row);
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
        "solver":"CryptoMiniSat",
        "solver_version":"5.8.0-rust1",
        "threads":1,
        "formula_sha256":formula_sha256,
        "formula_bytes":formula.len(),
        "encoding":encoding.statistics(),
        "build_ns":build_ns.to_string(),
        "install_ns_total":install_ns_total.to_string(),
        "timeout_seconds_per_query":limits.timeout_seconds,
        "conflict_request_per_query":limits.conflict_request,
        "queries":rows,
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
    println!("cms {} B{} {} queries", arm.name(), base_size, rows.len());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parser_and_assumptions_solve_toy_xor() {
        let instance = parse_dimacs_xor("p cnf 2 1\nx 1 2 0\n").unwrap();
        let mut solver = install(&instance);
        assert_eq!(
            solver.solve_with_assumptions(&[cms_literal(1), cms_literal(-2)]),
            Lbool::True
        );
        assert_eq!(
            solver.solve_with_assumptions(&[cms_literal(1), cms_literal(2)]),
            Lbool::False
        );
    }

    #[test]
    fn frozen_b2_target_order_is_deterministic() {
        let forward = target_panel(2, false).unwrap();
        let reverse = target_panel(2, true).unwrap();
        assert_eq!(forward.len(), 5);
        assert_eq!(forward[4].kind, "natural");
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

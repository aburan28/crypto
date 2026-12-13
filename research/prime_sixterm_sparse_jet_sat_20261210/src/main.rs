use prime_sixterm_sparse_jet_sat::emitter::{
    emit_query, ArithmeticStyle, Backend, CardinalityStyle, Encoding, MuxStyle, Rewrite, SumStyle,
};
use prime_sixterm_sparse_jet_sat::fixture::{eligible_toy_queries, prime31_query};
use prime_sixterm_sparse_jet_sat::generic_three_plus_three;
use prime_sixterm_sparse_jet_sat::ir::QueryClass;
use prime_sixterm_sparse_jet_sat::mutations::mutation_census;
use prime_sixterm_sparse_jet_sat::runner::{
    duplicate_block_control, enumerate_query, enumerate_random_system, RunLimits,
};
use prime_sixterm_sparse_jet_sat::scorer::score_rewrites;
use prime_sixterm_sparse_jet_sat::system::{random_matroid_system, system_from_query};
use serde::Serialize;
use sha2::{Digest, Sha256};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn main() -> Result<(), String> {
    let arguments = env::args().skip(1).collect::<Vec<_>>();
    let Some(command) = arguments.first().map(String::as_str) else {
        return Err(usage());
    };
    match command {
        "score" if arguments.len() == 4 => {
            let query = prime31_query(parse_size(&arguments[1])?, parse_class(&arguments[2])?)?;
            let summary = score_rewrites(&system_from_query(&query)?)?;
            write_json(Path::new(&arguments[3]), &summary)
        }
        "emit" if arguments.len() == 11 => {
            let query = prime31_query(parse_size(&arguments[1])?, parse_class(&arguments[2])?)?;
            let rewrite = parse_rewrite(&arguments[3..9])?;
            let emitted = emit_query(&system_from_query(&query)?, rewrite, &[])?;
            let mut text = emitted.text;
            text.push_str("(check-sat)\n");
            text.push_str(&format!(
                "(get-value ({}))\n",
                emitted.model_names.join(" ")
            ));
            fs::write(&arguments[9], text)
                .map_err(|error| format!("write {}: {error}", arguments[9]))?;
            write_json(Path::new(&arguments[10]), &emitted.statistics)
        }
        "run" if arguments.len() == 12 => {
            let size = parse_size(&arguments[2])?;
            let query = prime31_query(size, parse_class(&arguments[3])?)?;
            let rewrite = parse_rewrite(&arguments[4..10])?;
            let limits = if size >= 24 {
                RunLimits::heldout()
            } else {
                RunLimits::development()
            };
            let result = enumerate_query(&query, rewrite, Path::new(&arguments[1]), limits)?;
            write_run_result(&arguments[10], &arguments[11], &result)
        }
        "toy-list" if arguments.len() == 3 => {
            let p = parse_u64(&arguments[1], "toy field")?;
            let summaries = eligible_toy_queries(p)?
                .iter()
                .enumerate()
                .map(|(index, query)| {
                    Ok(ToyQuerySummary {
                        index,
                        id: query.id.clone(),
                        truth_supports: prime_sixterm_sparse_jet_sat::truth_supports(query)?.len(),
                    })
                })
                .collect::<Result<Vec<_>, String>>()?;
            write_json(Path::new(&arguments[2]), &summaries)
        }
        "toy-run" if arguments.len() == 12 => {
            let p = parse_u64(&arguments[2], "toy field")?;
            let index = parse_size(&arguments[3])?;
            let queries = eligible_toy_queries(p)?;
            let query = queries
                .get(index)
                .ok_or_else(|| format!("toy query index {index} is out of range"))?;
            let rewrite = parse_rewrite(&arguments[4..10])?;
            let result = enumerate_query(
                query,
                rewrite,
                Path::new(&arguments[1]),
                RunLimits::development(),
            )?;
            write_run_result(&arguments[10], &arguments[11], &result)
        }
        "random-run" if arguments.len() == 12 => {
            let size = parse_size(&arguments[2])?;
            let seed = parse_u64(&arguments[3], "random-matroid seed")?;
            let system = random_matroid_system(2_147_483_647, size, seed)?;
            let rewrite = parse_rewrite(&arguments[4..10])?;
            let result = enumerate_random_system(
                &system,
                rewrite,
                Path::new(&arguments[1]),
                RunLimits::development(),
            )?;
            write_run_result(&arguments[10], &arguments[11], &result)
        }
        "mutations" if arguments.len() == 2 => {
            write_json(Path::new(&arguments[1]), &mutation_census()?)
        }
        "duplicate-block-control" if arguments.len() == 12 => {
            let p = parse_u64(&arguments[2], "toy field")?;
            let index = parse_size(&arguments[3])?;
            let queries = eligible_toy_queries(p)?;
            let query = queries
                .get(index)
                .ok_or_else(|| format!("toy query index {index} is out of range"))?;
            let rewrite = parse_rewrite(&arguments[4..10])?;
            let result = duplicate_block_control(
                query,
                rewrite,
                Path::new(&arguments[1]),
                RunLimits::development(),
            )?;
            write_json(Path::new(&arguments[10]), &result)?;
            fs::write(&arguments[11], format!("{}\n", result.formula_sha256))
                .map_err(|error| format!("write {}: {error}", arguments[11]))
        }
        "toy-panel" if arguments.len() == 10 => {
            let p = parse_u64(&arguments[2], "toy field")?;
            let rewrite = parse_rewrite(&arguments[3..9])?;
            let queries = eligible_toy_queries(p)?;
            let mut rows = Vec::with_capacity(queries.len());
            let mut solver_binary_sha256 = None;
            let mut all_forbidden_counters_zero = true;
            let mut total_solver_children_user_ns = 0_u64;
            let mut total_solver_children_system_ns = 0_u64;
            let mut maximum_solver_children_rss_kib = 0_u64;
            for query in &queries {
                let result = enumerate_query(
                    query,
                    rewrite,
                    Path::new(&arguments[1]),
                    RunLimits::development(),
                )?;
                solver_binary_sha256.get_or_insert(result.solver_binary_sha256.clone());
                all_forbidden_counters_zero &= forbidden_counter_sum(&result)? == 0;
                total_solver_children_user_ns = total_solver_children_user_ns
                    .saturating_add(result.resources.solver_children_user_ns);
                total_solver_children_system_ns = total_solver_children_system_ns
                    .saturating_add(result.resources.solver_children_system_ns);
                maximum_solver_children_rss_kib = maximum_solver_children_rss_kib
                    .max(result.resources.solver_children_max_rss_kib);
                rows.push(ToyPanelRow::from_result(&result)?);
            }
            let receipt = ToyPanelReceipt {
                schema: "prime.sixterm-sparse-jet-toy-panel/v1".into(),
                field: p,
                rewrite,
                query_count: rows.len(),
                positive_queries: rows.iter().filter(|row| row.truth_supports > 0).count(),
                miss_queries: rows.iter().filter(|row| row.truth_supports == 0).count(),
                multi_output_queries: rows.iter().filter(|row| row.truth_supports > 1).count(),
                all_complete_exact: rows.iter().all(|row| row.complete_exact_output),
                all_final_unsat: rows.iter().all(|row| row.final_status == "unsat"),
                all_forbidden_counters_zero,
                total_models: rows.iter().map(|row| row.models).sum(),
                total_conflicts: rows.iter().map(|row| row.conflicts).sum(),
                total_decisions: rows.iter().map(|row| row.decisions).sum(),
                total_propagations: rows.iter().map(|row| row.propagations).sum(),
                total_finite_field_gb_calls: rows.iter().map(|row| row.finite_field_gb_calls).sum(),
                total_solver_process_wall_ns: rows
                    .iter()
                    .map(|row| row.solver_process_wall_ns)
                    .sum(),
                total_solver_children_user_ns,
                total_solver_children_system_ns,
                maximum_solver_children_rss_kib,
                solver_binary_sha256: solver_binary_sha256.unwrap_or_default(),
                rows,
                pcc: "unverified".into(),
            };
            write_compact_json(Path::new(&arguments[9]), &receipt)?;
            if receipt.all_complete_exact
                && receipt.all_final_unsat
                && receipt.all_forbidden_counters_zero
            {
                Ok(())
            } else {
                Err("toy panel contains a censored or incorrect row".into())
            }
        }
        "development-panel" if arguments.len() == 9 => {
            let rewrite = parse_rewrite(&arguments[2..8])?;
            let mut rows = Vec::with_capacity(8);
            let mut solver_binary_sha256 = None;
            for size in [8, 12, 16, 20] {
                for class in [QueryClass::Positive, QueryClass::PredictedMiss] {
                    let query = prime31_query(size, class)?;
                    let result = enumerate_query(
                        &query,
                        rewrite,
                        Path::new(&arguments[1]),
                        RunLimits::development(),
                    )?;
                    solver_binary_sha256.get_or_insert(result.solver_binary_sha256.clone());
                    rows.push(DevelopmentPanelRow::from_result(size, class, &result)?);
                }
            }
            let receipt = DevelopmentPanelReceipt {
                schema: "prime.sixterm-sparse-jet-development-panel/v1".into(),
                rewrite,
                sizes: vec![8, 12, 16, 20],
                all_complete_exact: rows.iter().all(|row| row.complete_exact_output),
                all_final_unsat: rows.iter().all(|row| row.final_status == "unsat"),
                all_forbidden_counters_zero: rows.iter().all(|row| row.forbidden_counter_sum == 0),
                censored_rows: rows.iter().filter(|row| row.censored).count(),
                solver_binary_sha256: solver_binary_sha256.unwrap_or_default(),
                rows,
                pcc: "unverified".into(),
            };
            write_json(Path::new(&arguments[8]), &receipt)?;
            if receipt.all_complete_exact
                && receipt.all_final_unsat
                && receipt.all_forbidden_counters_zero
            {
                Ok(())
            } else {
                Err("development panel contains a censored or incorrect row".into())
            }
        }
        "baseline-panel" if arguments.len() == 2 => {
            let mut rows = Vec::with_capacity(8);
            for size in [8, 12, 16, 20] {
                for class in [QueryClass::Positive, QueryClass::PredictedMiss] {
                    let query = prime31_query(size, class)?;
                    let start = Instant::now();
                    let result = generic_three_plus_three(&query)?;
                    let wall_ns = elapsed_ns(start.elapsed());
                    let truth = prime_sixterm_sparse_jet_sat::truth_supports(&query)?;
                    if result.supports != truth {
                        return Err(format!(
                            "generic baseline differs from truth for {}",
                            query.id
                        ));
                    }
                    let support_bytes =
                        serde_json::to_vec(&result.supports).map_err(|error| error.to_string())?;
                    rows.push(BaselinePanelRow {
                        base_size: size,
                        class,
                        query_id: query.id,
                        support_set_sha256: format!("{:x}", Sha256::digest(support_bytes)),
                        supports: result.supports.len(),
                        triples: result.counters.triples,
                        group_additions: result.counters.group_additions,
                        table_entries: result.counters.table_entries,
                        complement_probes: result.counters.complement_probes,
                        collision_candidates: result.counters.collision_candidates,
                        disjoint_candidates: result.counters.disjoint_candidates,
                        verifier_replays: result.counters.verifier_replays,
                        wall_ns,
                    });
                }
            }
            write_json(
                Path::new(&arguments[1]),
                &BaselinePanelReceipt {
                    schema: "prime.sixterm-generic-3plus3-panel/v1".into(),
                    all_exact: true,
                    rows,
                    pcc: "unverified".into(),
                },
            )
        }
        "random-panel" if arguments.len() == 9 => {
            let rewrite = parse_rewrite(&arguments[2..8])?;
            let mut rows = Vec::with_capacity(4);
            let mut solver_binary_sha256 = None;
            for size in [8, 12, 16, 20] {
                let system = random_matroid_system(2_147_483_647, size, 20_261_210)?;
                let result = enumerate_random_system(
                    &system,
                    rewrite,
                    Path::new(&arguments[1]),
                    RunLimits::development(),
                )?;
                solver_binary_sha256.get_or_insert(result.solver_binary_sha256.clone());
                rows.push(DevelopmentPanelRow::from_result(
                    size,
                    QueryClass::RandomMatroid,
                    &result,
                )?);
            }
            let receipt = DevelopmentPanelReceipt {
                schema: "prime.sixterm-sparse-jet-random-matroid-panel/v1".into(),
                rewrite,
                sizes: vec![8, 12, 16, 20],
                all_complete_exact: rows.iter().all(|row| row.complete_exact_output),
                all_final_unsat: rows.iter().all(|row| row.final_status == "unsat"),
                all_forbidden_counters_zero: rows.iter().all(|row| row.forbidden_counter_sum == 0),
                censored_rows: rows.iter().filter(|row| row.censored).count(),
                solver_binary_sha256: solver_binary_sha256.unwrap_or_default(),
                rows,
                pcc: "unverified".into(),
            };
            write_json(Path::new(&arguments[8]), &receipt)?;
            if receipt.all_complete_exact
                && receipt.all_final_unsat
                && receipt.all_forbidden_counters_zero
            {
                Ok(())
            } else {
                Err("random-matroid panel contains a censored or incorrect row".into())
            }
        }
        "analyze" if arguments.len() == 4 => {
            let candidate_bytes = fs::read(&arguments[1])
                .map_err(|error| format!("read {}: {error}", arguments[1]))?;
            let baseline_bytes = fs::read(&arguments[2])
                .map_err(|error| format!("read {}: {error}", arguments[2]))?;
            let candidate: serde_json::Value =
                serde_json::from_slice(&candidate_bytes).map_err(|error| error.to_string())?;
            let baseline: serde_json::Value =
                serde_json::from_slice(&baseline_bytes).map_err(|error| error.to_string())?;
            let positive_gb = evidence_series(&candidate, "positive", "finite_field_gb_calls")?;
            let miss_gb = evidence_series(&candidate, "predicted-miss", "finite_field_gb_calls")?;
            let generic_triples = evidence_series(&baseline, "positive", "triples")?;
            let positive_wall = evidence_series(&candidate, "positive", "solver_process_wall_ns")?;
            let miss_wall =
                evidence_series(&candidate, "predicted-miss", "solver_process_wall_ns")?;
            let generic_positive_wall = evidence_series(&baseline, "positive", "wall_ns")?;
            let generic_miss_wall = evidence_series(&baseline, "predicted-miss", "wall_ns")?;
            let sizes = positive_gb
                .iter()
                .map(|(size, _)| *size)
                .collect::<Vec<_>>();
            if sizes != miss_gb.iter().map(|(size, _)| *size).collect::<Vec<_>>()
                || sizes
                    != generic_triples
                        .iter()
                        .map(|(size, _)| *size)
                        .collect::<Vec<_>>()
            {
                return Err("candidate and baseline size ladders differ".into());
            }
            let exact_binomial_identity = positive_gb
                .iter()
                .chain(&miss_gb)
                .all(|&(size, work)| work == binomial(size, 6) as f64);
            let ratios = positive_gb
                .iter()
                .zip(&generic_triples)
                .map(|(&(size, candidate_work), &(_, generic_work))| {
                    serde_json::json!({
                        "base_size": size,
                        "candidate_gb_calls": candidate_work as u64,
                        "generic_triples": generic_work as u64,
                        "gb_calls_per_generic_triple": candidate_work / generic_work
                    })
                })
                .collect::<Vec<_>>();
            let positive_slope = theil_sen(&positive_gb)?;
            let miss_slope = theil_sen(&miss_gb)?;
            let candidate_lower_bound_slope = positive_slope.max(miss_slope);
            let threshold = 3.0;
            let receipt = serde_json::json!({
                "schema": "prime.sixterm-sparse-jet-verdict/v1",
                "candidate_artifact": arguments[1],
                "candidate_artifact_sha256": format!("{:x}", Sha256::digest(&candidate_bytes)),
                "baseline_artifact": arguments[2],
                "baseline_artifact_sha256": format!("{:x}", Sha256::digest(&baseline_bytes)),
                "sizes": sizes,
                "exact_gb_calls_equal_binomial_b_choose_6": exact_binomial_identity,
                "solver_native_measure": "finite_field_gb_calls",
                "candidate_positive_theil_sen": positive_slope,
                "candidate_miss_theil_sen": miss_slope,
                "complete_charged_work_lower_bound_theil_sen": candidate_lower_bound_slope,
                "generic_triples_theil_sen": theil_sen(&generic_triples)?,
                "positive_solver_wall_theil_sen": theil_sen(&positive_wall)?,
                "miss_solver_wall_theil_sen": theil_sen(&miss_wall)?,
                "generic_positive_wall_theil_sen": theil_sen(&generic_positive_wall)?,
                "generic_miss_wall_theil_sen": theil_sen(&generic_miss_wall)?,
                "b20_positive_wall_ratio_to_generic": last_ratio(&positive_wall, &generic_positive_wall)?,
                "b20_miss_wall_ratio_to_generic": last_ratio(&miss_wall, &generic_miss_wall)?,
                "finite_work_ratios": ratios,
                "maximum_allowed_solver_slope": threshold,
                "maximum_allowed_charged_slope": threshold,
                "solver_slope_gate_passed": positive_slope < threshold && miss_slope < threshold,
                "charged_slope_gate_passed": candidate_lower_bound_slope < threshold,
                "heldout_b24_b31_opened": false,
                "verdict": "KILL_SIXTERM_SPARSE_JET_LOCATOR",
                "scope": "frozen support-mask/ordered-selector rewrites with cvc5 QF_FF gb/split and exact Mersenne QF_BV; not a claim against SAT/SMT or Frobenius--Stickelberger identities in general",
                "pcc": "unverified"
            });
            write_json(Path::new(&arguments[3]), &receipt)
        }
        _ => Err(usage()),
    }
}

fn parse_rewrite(arguments: &[String]) -> Result<Rewrite, String> {
    if arguments.len() != 6 {
        return Err("rewrite requires six fields".into());
    }
    Ok(Rewrite {
        encoding: match arguments[0].as_str() {
            "mask" => Encoding::SupportMask,
            "ordered" => Encoding::OrderedSelectors,
            _ => return Err("encoding must be mask or ordered".into()),
        },
        mux: match arguments[1].as_str() {
            "balanced" => MuxStyle::Balanced,
            "linear" => MuxStyle::Linear,
            _ => return Err("mux must be balanced or linear".into()),
        },
        sum: match arguments[2].as_str() {
            "balanced" => SumStyle::Balanced,
            "left" => SumStyle::LeftFold,
            _ => return Err("sum must be balanced or left".into()),
        },
        arithmetic: match arguments[3].as_str() {
            "inline" => ArithmeticStyle::Inline,
            "ssa" => ArithmeticStyle::Ssa,
            _ => return Err("arithmetic must be inline or ssa".into()),
        },
        cardinality: match arguments[4].as_str() {
            "sequential" => CardinalityStyle::SequentialCounter,
            "totalizer" => CardinalityStyle::Totalizer,
            _ => return Err("cardinality must be sequential or totalizer".into()),
        },
        backend: match arguments[5].as_str() {
            "qfff-gb" => Backend::QfffGb,
            "qfff-split" => Backend::QfffSplit,
            "qfbv" => Backend::QfbvMersenneCadical,
            _ => return Err("backend must be qfff-gb, qfff-split or qfbv".into()),
        },
    })
}

fn parse_size(value: &str) -> Result<usize, String> {
    value
        .parse()
        .map_err(|error| format!("invalid base size {value:?}: {error}"))
}

fn parse_u64(value: &str, label: &str) -> Result<u64, String> {
    value
        .parse()
        .map_err(|error| format!("invalid {label} {value:?}: {error}"))
}

fn parse_class(value: &str) -> Result<QueryClass, String> {
    match value {
        "positive" => Ok(QueryClass::Positive),
        "miss" => Ok(QueryClass::PredictedMiss),
        _ => Err("class must be positive or miss".into()),
    }
}

fn write_json(path: &Path, value: &impl serde::Serialize) -> Result<(), String> {
    let mut bytes = serde_json::to_vec_pretty(value).map_err(|error| error.to_string())?;
    bytes.push(b'\n');
    fs::write(path, bytes).map_err(|error| format!("write {}: {error}", path.display()))
}

fn write_run_result(
    output: &str,
    formula_sha: &str,
    result: &prime_sixterm_sparse_jet_sat::runner::EnumerationResult,
) -> Result<(), String> {
    write_json(Path::new(output), result)?;
    fs::write(formula_sha, format!("{}\n", result.formula_sha256))
        .map_err(|error| format!("write {formula_sha}: {error}"))?;
    if result.complete_exact_output {
        Ok(())
    } else {
        Err("solver output is censored, incomplete or differs from truth".into())
    }
}

#[derive(Serialize)]
struct ToyQuerySummary {
    index: usize,
    id: String,
    truth_supports: usize,
}

#[derive(Serialize)]
struct ToyPanelReceipt {
    schema: String,
    field: u64,
    rewrite: Rewrite,
    query_count: usize,
    positive_queries: usize,
    miss_queries: usize,
    multi_output_queries: usize,
    all_complete_exact: bool,
    all_final_unsat: bool,
    all_forbidden_counters_zero: bool,
    total_models: usize,
    total_conflicts: u64,
    total_decisions: u64,
    total_propagations: u64,
    total_finite_field_gb_calls: u64,
    total_solver_process_wall_ns: u64,
    total_solver_children_user_ns: u64,
    total_solver_children_system_ns: u64,
    maximum_solver_children_rss_kib: u64,
    solver_binary_sha256: String,
    rows: Vec<ToyPanelRow>,
    pcc: String,
}

#[derive(Serialize)]
struct ToyPanelRow {
    query_id: String,
    formula_sha256: String,
    support_set_sha256: String,
    models: usize,
    truth_supports: usize,
    final_status: String,
    complete_exact_output: bool,
    conflicts: u64,
    decisions: u64,
    propagations: u64,
    finite_field_gb_calls: u64,
    solver_process_wall_ns: u64,
}

impl ToyPanelRow {
    fn from_result(
        result: &prime_sixterm_sparse_jet_sat::runner::EnumerationResult,
    ) -> Result<Self, String> {
        let model_bytes = serde_json::to_vec(&result.models).map_err(|error| error.to_string())?;
        Ok(Self {
            query_id: result.query_id.clone(),
            formula_sha256: result.formula_sha256.clone(),
            support_set_sha256: format!("{:x}", Sha256::digest(model_bytes)),
            models: result.models.len(),
            truth_supports: result.truth_supports,
            final_status: result.final_status.clone(),
            complete_exact_output: result.complete_exact_output,
            conflicts: result.solver_counters.conflicts,
            decisions: result.solver_counters.decisions,
            propagations: result.solver_counters.propagations,
            finite_field_gb_calls: result.solver_counters.finite_field_gb_calls,
            solver_process_wall_ns: result.solver_process_wall_ns,
        })
    }
}

#[derive(Serialize)]
struct DevelopmentPanelReceipt {
    schema: String,
    rewrite: Rewrite,
    sizes: Vec<usize>,
    all_complete_exact: bool,
    all_final_unsat: bool,
    all_forbidden_counters_zero: bool,
    censored_rows: usize,
    solver_binary_sha256: String,
    rows: Vec<DevelopmentPanelRow>,
    pcc: String,
}

#[derive(Serialize)]
struct DevelopmentPanelRow {
    base_size: usize,
    class: QueryClass,
    query_id: String,
    formula_sha256: String,
    support_set_sha256: String,
    models: usize,
    truth_supports: usize,
    blocking_clauses: usize,
    verifier_replays: usize,
    final_status: String,
    censored: bool,
    censor_reason: Option<String>,
    complete_exact_output: bool,
    forbidden_counter_sum: u64,
    conflicts: u64,
    decisions: u64,
    propagations: u64,
    finite_field_conflicts: u64,
    finite_field_gb_calls: u64,
    formula_construction_ns: u64,
    model_replay_ns: u64,
    truth_scan_ns: u64,
    solver_process_wall_ns: u64,
    solver_children_user_ns: u64,
    solver_children_system_ns: u64,
    solver_children_max_rss_kib: u64,
}

impl DevelopmentPanelRow {
    fn from_result(
        base_size: usize,
        class: QueryClass,
        result: &prime_sixterm_sparse_jet_sat::runner::EnumerationResult,
    ) -> Result<Self, String> {
        let model_bytes = serde_json::to_vec(&result.models).map_err(|error| error.to_string())?;
        Ok(Self {
            base_size,
            class,
            query_id: result.query_id.clone(),
            formula_sha256: result.formula_sha256.clone(),
            support_set_sha256: format!("{:x}", Sha256::digest(model_bytes)),
            models: result.models.len(),
            truth_supports: result.truth_supports,
            blocking_clauses: result.blocking_clauses,
            verifier_replays: result.verifier_replays,
            final_status: result.final_status.clone(),
            censored: result.censored,
            censor_reason: result.censor_reason.clone(),
            complete_exact_output: result.complete_exact_output,
            forbidden_counter_sum: forbidden_counter_sum(result)?,
            conflicts: result.solver_counters.conflicts,
            decisions: result.solver_counters.decisions,
            propagations: result.solver_counters.propagations,
            finite_field_conflicts: result.solver_counters.finite_field_conflicts,
            finite_field_gb_calls: result.solver_counters.finite_field_gb_calls,
            formula_construction_ns: result.formula_construction_ns,
            model_replay_ns: result.model_replay_ns,
            truth_scan_ns: result.truth_scan_ns,
            solver_process_wall_ns: result.solver_process_wall_ns,
            solver_children_user_ns: result.resources.solver_children_user_ns,
            solver_children_system_ns: result.resources.solver_children_system_ns,
            solver_children_max_rss_kib: result.resources.solver_children_max_rss_kib,
        })
    }
}

#[derive(Serialize)]
struct BaselinePanelReceipt {
    schema: String,
    all_exact: bool,
    rows: Vec<BaselinePanelRow>,
    pcc: String,
}

#[derive(Serialize)]
struct BaselinePanelRow {
    base_size: usize,
    class: QueryClass,
    query_id: String,
    support_set_sha256: String,
    supports: usize,
    triples: u64,
    group_additions: u64,
    table_entries: u64,
    complement_probes: u64,
    collision_candidates: u64,
    disjoint_candidates: u64,
    verifier_replays: u64,
    wall_ns: u64,
}

fn elapsed_ns(duration: std::time::Duration) -> u64 {
    duration.as_nanos().try_into().unwrap_or(u64::MAX)
}

fn evidence_series(
    evidence: &serde_json::Value,
    class: &str,
    field: &str,
) -> Result<Vec<(usize, f64)>, String> {
    let rows = evidence["rows"]
        .as_array()
        .ok_or("evidence rows are missing")?;
    let mut values = rows
        .iter()
        .filter(|row| row["class"].as_str() == Some(class))
        .map(|row| {
            let size = row["base_size"]
                .as_u64()
                .ok_or_else(|| format!("missing base_size in {class} row"))?
                .try_into()
                .map_err(|_| "base_size does not fit usize".to_string())?;
            let value = row[field]
                .as_u64()
                .ok_or_else(|| format!("missing {field} in {class} row"))?;
            Ok((size, value as f64))
        })
        .collect::<Result<Vec<_>, String>>()?;
    values.sort_by_key(|&(size, _)| size);
    if values.len() < 2 || values.iter().any(|&(_, value)| value <= 0.0) {
        return Err(format!("invalid {field} series for class {class}"));
    }
    Ok(values)
}

fn theil_sen(series: &[(usize, f64)]) -> Result<f64, String> {
    let mut slopes = Vec::new();
    for left in 0..series.len() {
        for right in left + 1..series.len() {
            let denominator = ((series[right].0 as f64) / (series[left].0 as f64)).ln();
            if denominator == 0.0 {
                return Err("duplicate size in Theil--Sen series".into());
            }
            slopes.push((series[right].1 / series[left].1).ln() / denominator);
        }
    }
    slopes.sort_by(f64::total_cmp);
    let middle = slopes.len() / 2;
    Ok(if slopes.len() % 2 == 0 {
        (slopes[middle - 1] + slopes[middle]) / 2.0
    } else {
        slopes[middle]
    })
}

fn last_ratio(left: &[(usize, f64)], right: &[(usize, f64)]) -> Result<f64, String> {
    let Some(&(left_size, left_value)) = left.last() else {
        return Err("left ratio series is empty".into());
    };
    let Some(&(right_size, right_value)) = right.last() else {
        return Err("right ratio series is empty".into());
    };
    if left_size != right_size || right_value == 0.0 {
        return Err("ratio series endpoints differ".into());
    }
    Ok(left_value / right_value)
}

fn binomial(n: usize, k: usize) -> usize {
    let k = k.min(n.saturating_sub(k));
    (0..k).fold(1_usize, |value, index| value * (n - index) / (index + 1))
}

fn forbidden_counter_sum(
    result: &prime_sixterm_sparse_jet_sat::runner::EnumerationResult,
) -> Result<u64, String> {
    Ok(serde_json::to_value(&result.query_statistics.forbidden)
        .map_err(|error| error.to_string())?
        .as_object()
        .ok_or("forbidden counters did not serialize as an object")?
        .values()
        .filter_map(serde_json::Value::as_u64)
        .sum())
}

fn write_compact_json(path: &Path, value: &impl serde::Serialize) -> Result<(), String> {
    let mut bytes = serde_json::to_vec(value).map_err(|error| error.to_string())?;
    bytes.push(b'\n');
    fs::write(path, bytes).map_err(|error| format!("write {}: {error}", path.display()))
}

fn usage() -> String {
    "usage:\n  prime-sixterm-sparse-jet-sat score <B> <positive|miss> <out.json>\n  prime-sixterm-sparse-jet-sat emit <B> <class> <encoding> <mux> <sum> <arithmetic> <cardinality> <backend> <out.smt2> <stats.json>\n  prime-sixterm-sparse-jet-sat run <cvc5> <B> <class> <encoding> <mux> <sum> <arithmetic> <cardinality> <backend> <out.json> <formula-sha.txt>\n  prime-sixterm-sparse-jet-sat toy-list <31|127> <out.json>\n  prime-sixterm-sparse-jet-sat toy-run <cvc5> <31|127> <query-index> <encoding> <mux> <sum> <arithmetic> <cardinality> <backend> <out.json> <formula-sha.txt>\n  prime-sixterm-sparse-jet-sat toy-panel <cvc5> <31|127> <encoding> <mux> <sum> <arithmetic> <cardinality> <backend> <out.json>\n  prime-sixterm-sparse-jet-sat development-panel <cvc5> <encoding> <mux> <sum> <arithmetic> <cardinality> <backend> <out.json>\n  prime-sixterm-sparse-jet-sat baseline-panel <out.json>\n  prime-sixterm-sparse-jet-sat random-panel <cvc5> <encoding> <mux> <sum> <arithmetic> <cardinality> <backend> <out.json>\n  prime-sixterm-sparse-jet-sat random-run <cvc5> <B> <seed> <encoding> <mux> <sum> <arithmetic> <cardinality> <backend> <out.json> <formula-sha.txt>\n  prime-sixterm-sparse-jet-sat analyze <candidate.json> <baseline.json> <out.json>\n  prime-sixterm-sparse-jet-sat mutations <out.json>\n  prime-sixterm-sparse-jet-sat duplicate-block-control <cvc5> <31|127> <query-index> <encoding> <mux> <sum> <arithmetic> <cardinality> <backend> <out.json> <formula-sha.txt>".into()
}

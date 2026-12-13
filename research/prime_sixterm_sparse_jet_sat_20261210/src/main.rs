use prime_sixterm_sparse_jet_sat::emitter::{
    emit_query, ArithmeticStyle, Backend, CardinalityStyle, Encoding, MuxStyle, Rewrite, SumStyle,
};
use prime_sixterm_sparse_jet_sat::fixture::{eligible_toy_queries, prime31_query};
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
    "usage:\n  prime-sixterm-sparse-jet-sat score <B> <positive|miss> <out.json>\n  prime-sixterm-sparse-jet-sat emit <B> <class> <encoding> <mux> <sum> <arithmetic> <cardinality> <backend> <out.smt2> <stats.json>\n  prime-sixterm-sparse-jet-sat run <cvc5> <B> <class> <encoding> <mux> <sum> <arithmetic> <cardinality> <backend> <out.json> <formula-sha.txt>\n  prime-sixterm-sparse-jet-sat toy-list <31|127> <out.json>\n  prime-sixterm-sparse-jet-sat toy-run <cvc5> <31|127> <query-index> <encoding> <mux> <sum> <arithmetic> <cardinality> <backend> <out.json> <formula-sha.txt>\n  prime-sixterm-sparse-jet-sat toy-panel <cvc5> <31|127> <encoding> <mux> <sum> <arithmetic> <cardinality> <backend> <out.json>\n  prime-sixterm-sparse-jet-sat random-run <cvc5> <B> <seed> <encoding> <mux> <sum> <arithmetic> <cardinality> <backend> <out.json> <formula-sha.txt>\n  prime-sixterm-sparse-jet-sat mutations <out.json>\n  prime-sixterm-sparse-jet-sat duplicate-block-control <cvc5> <31|127> <query-index> <encoding> <mux> <sum> <arithmetic> <cardinality> <backend> <out.json> <formula-sha.txt>".into()
}

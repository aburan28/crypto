use prime_report_t_selector_sat::{
    emit_query, enumerate_models, load_f8191_seed0_fixture, run_mutation_controls,
    score_rewrite_product, toy_control_spec, ArithmeticStyle, Backend, MuxStyle, Rewrite,
};
use serde_json::json;
use std::path::Path;

fn main() -> Result<(), String> {
    let mut arguments = std::env::args().skip(1);
    let command = arguments
        .next()
        .ok_or(
            "usage: emit <census.gz> <size> <arm> | control <cvc5> <p> <size> <arm> | run <cvc5> <census.gz> <size> <retained-arm> | score <census.gz> <size> | mutations",
        )?;
    match command.as_str() {
        "emit" => emit_command(arguments.collect()),
        "control" => control_command(arguments.collect()),
        "run" => run_command(arguments.collect()),
        "score" => score_command(arguments.collect()),
        "mutations" => mutation_command(arguments.collect()),
        _ => Err(format!("unknown command {command:?}")),
    }
}

fn run_command(arguments: Vec<String>) -> Result<(), String> {
    let [cvc5, path, size, arm] = arguments.as_slice() else {
        return Err("usage: run <cvc5> <census.gz> <size> <retained-arm>".into());
    };
    let size = size
        .parse::<usize>()
        .map_err(|error| format!("invalid prefix size: {error}"))?;
    if ![4, 8, 12, 16, 24].contains(&size) {
        return Err("size is outside the frozen ladder".into());
    }
    let mut spec = load_f8191_seed0_fixture(Path::new(path))?;
    spec.left.truncate(size);
    spec.right.truncate(size);
    let result = enumerate_models(&spec, parse_retained_arm(arm)?, Path::new(cvc5))?;
    println!(
        "{}",
        serde_json::to_string_pretty(&result).map_err(|error| error.to_string())?
    );
    Ok(())
}

fn mutation_command(arguments: Vec<String>) -> Result<(), String> {
    if !arguments.is_empty() {
        return Err("usage: mutations".into());
    }
    let report = run_mutation_controls()?;
    println!(
        "{}",
        serde_json::to_string_pretty(&report).map_err(|error| error.to_string())?
    );
    if report.all_rejected {
        Ok(())
    } else {
        Err("one or more mutation controls survived".into())
    }
}

fn score_command(arguments: Vec<String>) -> Result<(), String> {
    let [path, size] = arguments.as_slice() else {
        return Err("usage: score <census.gz> <size>".into());
    };
    let size = size
        .parse::<usize>()
        .map_err(|error| format!("invalid prefix size: {error}"))?;
    if ![4, 8, 12, 16, 24].contains(&size) {
        return Err("size is outside the frozen ladder".into());
    }
    let mut spec = load_f8191_seed0_fixture(Path::new(path))?;
    spec.left.truncate(size);
    spec.right.truncate(size);
    let report = score_rewrite_product(&spec)?;
    println!(
        "{}",
        serde_json::to_string_pretty(&report).map_err(|error| error.to_string())?
    );
    Ok(())
}

fn emit_command(arguments: Vec<String>) -> Result<(), String> {
    let [path, size, arm] = arguments.as_slice() else {
        return Err("usage: emit <census.gz> <size> <arm>".into());
    };
    let size = size
        .parse::<usize>()
        .map_err(|error| format!("invalid prefix size: {error}"))?;
    let backend = parse_backend(arm)?;
    let mut spec = load_f8191_seed0_fixture(Path::new(path))?;
    if ![4, 8, 12, 16, 24].contains(&size) {
        return Err("size is outside the frozen ladder".into());
    }
    spec.left.truncate(size);
    spec.right.truncate(size);
    let query = emit_query(&spec, frozen_rewrite(backend), &[])?;
    eprintln!(
        "{}",
        serde_json::to_string(&json!({
            "schema": "prime.report-t-selector-emission/v1",
            "spec_id": spec.id,
            "size": size,
            "arm": arm,
            "statistics": query.statistics,
            "pcc": "unverified"
        }))
        .map_err(|error| error.to_string())?
    );
    print!("{}", query.text);
    Ok(())
}

fn control_command(arguments: Vec<String>) -> Result<(), String> {
    let [cvc5, field, size, arm] = arguments.as_slice() else {
        return Err("usage: control <cvc5> <p> <size> <arm>".into());
    };
    let field = field
        .parse::<u64>()
        .map_err(|error| format!("invalid toy field: {error}"))?;
    let size = size
        .parse::<usize>()
        .map_err(|error| format!("invalid toy size: {error}"))?;
    let backend = parse_backend(arm)?;
    let spec = toy_control_spec(field, size)?;
    let result = enumerate_models(&spec, frozen_rewrite(backend), Path::new(cvc5))?;
    println!(
        "{}",
        serde_json::to_string_pretty(&result).map_err(|error| error.to_string())?
    );
    Ok(())
}

fn parse_backend(arm: &str) -> Result<Backend, String> {
    match arm {
        "qfff-gb" => Ok(Backend::QfffGb),
        "qfff-split" => Ok(Backend::QfffSplit),
        "qfbv-mersenne-cadical" => Ok(Backend::QfbvMersenneCadical),
        _ => Err(format!("unknown arm {arm:?}")),
    }
}

fn parse_retained_arm(arm: &str) -> Result<Rewrite, String> {
    let (arithmetic, backend) = match arm {
        "balanced-inline-shared-qfff-gb" => (ArithmeticStyle::Inline, Backend::QfffGb),
        "balanced-inline-shared-qfff-split" => (ArithmeticStyle::Inline, Backend::QfffSplit),
        "balanced-inline-shared-qfbv-mersenne-cadical" => {
            (ArithmeticStyle::Inline, Backend::QfbvMersenneCadical)
        }
        "balanced-ssa-shared-qfff-gb" => (ArithmeticStyle::Ssa, Backend::QfffGb),
        "balanced-ssa-shared-qfff-split" => (ArithmeticStyle::Ssa, Backend::QfffSplit),
        "balanced-ssa-shared-qfbv-mersenne-cadical" => {
            (ArithmeticStyle::Ssa, Backend::QfbvMersenneCadical)
        }
        _ => return Err(format!("arm {arm:?} is not in the frozen retained corpus")),
    };
    Ok(Rewrite {
        mux: MuxStyle::Balanced,
        arithmetic,
        share_dickson_denominator_square: true,
        backend,
    })
}

fn frozen_rewrite(backend: Backend) -> Rewrite {
    Rewrite {
        mux: MuxStyle::Balanced,
        arithmetic: ArithmeticStyle::Ssa,
        share_dickson_denominator_square: true,
        backend,
    }
}

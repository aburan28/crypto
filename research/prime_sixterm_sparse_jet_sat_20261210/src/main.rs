use prime_sixterm_sparse_jet_sat::emitter::{
    emit_query, ArithmeticStyle, Backend, CardinalityStyle, Encoding, MuxStyle, Rewrite, SumStyle,
};
use prime_sixterm_sparse_jet_sat::fixture::prime31_query;
use prime_sixterm_sparse_jet_sat::ir::QueryClass;
use prime_sixterm_sparse_jet_sat::runner::enumerate_query;
use prime_sixterm_sparse_jet_sat::scorer::score_rewrites;
use prime_sixterm_sparse_jet_sat::system::system_from_query;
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
            let query = prime31_query(parse_size(&arguments[2])?, parse_class(&arguments[3])?)?;
            let rewrite = parse_rewrite(&arguments[4..10])?;
            let result = enumerate_query(&query, rewrite, Path::new(&arguments[1]))?;
            write_json(Path::new(&arguments[10]), &result)?;
            if !result.complete_exact_output {
                return Err("solver output is incomplete or differs from truth".into());
            }
            fs::write(&arguments[11], format!("{}\n", result.formula_sha256))
                .map_err(|error| format!("write {}: {error}", arguments[11]))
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

fn usage() -> String {
    "usage:\n  prime-sixterm-sparse-jet-sat score <B> <positive|miss> <out.json>\n  prime-sixterm-sparse-jet-sat emit <B> <class> <encoding> <mux> <sum> <arithmetic> <cardinality> <backend> <out.smt2> <stats.json>\n  prime-sixterm-sparse-jet-sat run <cvc5> <B> <class> <encoding> <mux> <sum> <arithmetic> <cardinality> <backend> <out.json> <formula-sha.txt>".into()
}

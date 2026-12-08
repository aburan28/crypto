use e40_m5_selector_sat::{validate_dimacs, BooleanEncoding, EncodingStatistics, RelationSpec};
use serde::Serialize;
use sha2::{Digest, Sha256};
use std::env;
use std::fs::{self, OpenOptions};
use std::io::Write;

const MANIFEST_SCHEMA: &str = "e40.m5-selector-artifact-manifest/v1";

#[derive(Serialize)]
struct ArtifactManifest {
    schema: &'static str,
    case_id: String,
    relation_sha256: String,
    gate_ir_sha256: String,
    rendering: &'static str,
    formula_bytes: usize,
    formula_sha256: String,
    statistics: EncodingStatistics,
    pcc: &'static str,
}

fn digest(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

fn parse_u64(name: &str, value: &str) -> Result<u64, String> {
    value
        .parse::<u64>()
        .map_err(|_| format!("invalid {name}: {value:?}"))
}

fn frozen_case(p: u64, degree: u64, r: u64, s: u64) -> bool {
    [
        (8191, 8, 7706, 1806),
        (8191, 8, 0, 2791),
        (8191, 16, 1283, 3333),
        (8191, 16, 1, 1857),
        (131071, 16, 79498, 55590),
        (131071, 16, 0, 81538),
        (131071, 32, 48707, 113968),
        (131071, 32, 0, 81538),
    ]
    .contains(&(p, degree, r, s))
}

fn read_relation(path: &str) -> Result<RelationSpec, String> {
    let bytes = fs::read(path).map_err(|error| format!("read {path}: {error}"))?;
    let relation = serde_json::from_slice::<RelationSpec>(&bytes)
        .map_err(|error| format!("parse {path}: {error}"))?;
    relation.validate()?;
    Ok(relation)
}

fn write_new(path: &str, bytes: &[u8]) -> Result<(), String> {
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|error| format!("create {path}: {error}"))?;
    file.write_all(bytes)
        .map_err(|error| format!("write {path}: {error}"))
}

fn write_json_new(path: &str, value: &impl Serialize) -> Result<(), String> {
    let mut bytes = serde_json::to_vec_pretty(value).map_err(|error| error.to_string())?;
    bytes.push(b'\n');
    write_new(path, &bytes)
}

fn usage() -> String {
    [
        "usage:",
        "  e40-m5-selector-sat generate <p> <B> <target-x> <target-y> <relation.json>",
        "  e40-m5-selector-sat stats <relation.json>",
        "  e40-m5-selector-sat encode <relation.json> <cnf|xnf> <formula> <manifest.json>",
        "  e40-m5-selector-sat verify-formula <relation.json> <cnf|xnf> <formula>",
        "  e40-m5-selector-sat verify-model <relation.json> <solver-output>",
        "  e40-m5-selector-sat verify-prefix <relation.json> <external-record.json>",
    ]
    .join("\n")
}

fn main() -> Result<(), String> {
    let arguments = env::args().skip(1).collect::<Vec<_>>();
    let Some(command) = arguments.first().map(String::as_str) else {
        return Err(usage());
    };
    match command {
        "generate" if arguments.len() == 6 => {
            let p = parse_u64("p", &arguments[1])?;
            let degree = parse_u64("Dickson degree", &arguments[2])?;
            let r = parse_u64("target x", &arguments[3])?;
            let s = parse_u64("target y", &arguments[4])?;
            if !frozen_case(p, degree, r, s) {
                return Err("requested tuple is outside the eight frozen protocol cases".into());
            }
            write_json_new(&arguments[5], &RelationSpec::frozen(p, degree, r, s)?)?;
        }
        "stats" if arguments.len() == 2 => {
            let relation = read_relation(&arguments[1])?;
            let encoding = BooleanEncoding::from_relation(&relation)?;
            println!(
                "{}",
                serde_json::to_string_pretty(&encoding.statistics())
                    .map_err(|error| error.to_string())?
            );
        }
        "encode" if arguments.len() == 5 => {
            let relation = read_relation(&arguments[1])?;
            let encoding = BooleanEncoding::from_relation(&relation)?;
            let (rendering, formula, native_xor) = match arguments[2].as_str() {
                "cnf" => ("ordinary_cnf", encoding.to_dimacs(), false),
                "xnf" => ("cnf_xor", encoding.to_cnf_xor(), true),
                value => return Err(format!("unknown rendering {value:?}")),
            };
            validate_dimacs(&formula, native_xor)?;
            encoding.verify_rendering(&formula, native_xor)?;
            write_new(&arguments[3], formula.as_bytes())?;
            let statistics = encoding.statistics();
            let manifest = ArtifactManifest {
                schema: MANIFEST_SCHEMA,
                case_id: relation.case_id,
                relation_sha256: statistics.relation_sha256.clone(),
                gate_ir_sha256: encoding.gate_ir_sha256()?,
                rendering,
                formula_bytes: formula.len(),
                formula_sha256: digest(formula.as_bytes()),
                statistics,
                pcc: "unverified",
            };
            write_json_new(&arguments[4], &manifest)?;
        }
        "verify-formula" if arguments.len() == 4 => {
            let relation = read_relation(&arguments[1])?;
            let encoding = BooleanEncoding::from_relation(&relation)?;
            let native_xor = match arguments[2].as_str() {
                "cnf" => false,
                "xnf" => true,
                value => return Err(format!("unknown rendering {value:?}")),
            };
            let formula = fs::read_to_string(&arguments[3])
                .map_err(|error| format!("read {}: {error}", arguments[3]))?;
            encoding.verify_rendering(&formula, native_xor)?;
            println!("{}", digest(formula.as_bytes()));
        }
        "verify-model" if arguments.len() == 3 => {
            let relation = read_relation(&arguments[1])?;
            let encoding = BooleanEncoding::from_relation(&relation)?;
            let output = fs::read_to_string(&arguments[2])
                .map_err(|error| format!("read {}: {error}", arguments[2]))?;
            let witness = encoding.decode_solver_model(&relation, &output)?;
            println!(
                "{}",
                serde_json::to_string_pretty(&witness).map_err(|error| error.to_string())?
            );
        }
        "verify-prefix" if arguments.len() == 3 => {
            let relation = read_relation(&arguments[1])?;
            let encoding = BooleanEncoding::from_relation(&relation)?;
            let bytes = fs::read(&arguments[2])
                .map_err(|error| format!("read {}: {error}", arguments[2]))?;
            let record = serde_json::from_slice::<serde_json::Value>(&bytes)
                .map_err(|error| format!("parse {}: {error}", arguments[2]))?;
            if record.get("status").and_then(serde_json::Value::as_str) != Some("sat") {
                return Err("external record does not declare SAT".into());
            }
            let prefix = record
                .get("model")
                .and_then(serde_json::Value::as_str)
                .ok_or("external SAT record has no semantic model prefix")?;
            let witness = encoding.decode_semantic_prefix(&relation, prefix)?;
            println!(
                "{}",
                serde_json::to_string_pretty(&witness).map_err(|error| error.to_string())?
            );
        }
        _ => return Err(usage()),
    }
    Ok(())
}

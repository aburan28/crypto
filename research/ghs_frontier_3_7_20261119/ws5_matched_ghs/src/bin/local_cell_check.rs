//! Strict native validator for one restricted-GHS high/top primary cell.

use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{env, fs, path::Path, process};

const REVISION: &str = "1132a0eb649ad49894eb2390a7cfc063af84004b";
const ARM: &str = "strong-b8-mul5-walker-table";

fn u64_field(row: &Value, field: &str) -> Result<u64, String> {
    row.get(field)
        .and_then(Value::as_u64)
        .ok_or_else(|| format!("missing/non-u64 field {field}"))
}

fn str_field<'a>(row: &'a Value, field: &str) -> Result<&'a str, String> {
    row.get(field)
        .and_then(Value::as_str)
        .ok_or_else(|| format!("missing/non-string field {field}"))
}

fn bool_field(row: &Value, field: &str) -> Result<bool, String> {
    row.get(field)
        .and_then(Value::as_bool)
        .ok_or_else(|| format!("missing/non-bool field {field}"))
}

fn validate(raw: &[u8], path: &Path, q: u64, seed: u64) -> Result<Value, String> {
    if !matches!(q, 2_097_091 | 4_194_271) {
        return Err(format!("q={q} is outside the frozen high/top cells"));
    }
    if !matches!(seed, 1..=3) {
        return Err(format!("seed={seed} is outside the frozen seed set"));
    }

    let rows: Vec<Value> = raw
        .split(|byte| *byte == b'\n')
        .enumerate()
        .filter(|(_, line)| !line.iter().all(u8::is_ascii_whitespace))
        .map(|(index, line)| {
            serde_json::from_slice(line)
                .map_err(|error| format!("{}:{} is not JSON: {error}", path.display(), index + 1))
        })
        .collect::<Result<_, _>>()?;
    if rows.len() != 5 {
        return Err(format!("cell has {} rows, expected exactly 5", rows.len()));
    }

    let instances: Vec<&Value> = rows
        .iter()
        .filter(|row| row.get("rec").and_then(Value::as_str) == Some("instance"))
        .collect();
    if instances.len() != 1 {
        return Err(format!(
            "instance census is {}, expected 1",
            instances.len()
        ));
    }
    let instance = instances[0];
    let ell = u64_field(instance, "ell")?;
    let target = u64_field(instance, "ic_target")?;
    if u64_field(instance, "q")? != q
        || u64_field(instance, "seed")? != seed
        || str_field(instance, "source_revision")? != REVISION
        || str_field(instance, "target_policy")? != "ic-repeat"
    {
        return Err("instance binding changed".into());
    }

    let calibrations: Vec<&Value> = rows
        .iter()
        .filter(|row| row.get("rec").and_then(Value::as_str) == Some("calibration"))
        .collect();
    if calibrations.len() != 1 {
        return Err(format!(
            "calibration census is {}, expected 1",
            calibrations.len()
        ));
    }
    let calibration = calibrations[0];
    if u64_field(calibration, "q")? != q
        || u64_field(calibration, "seed")? != seed
        || u64_field(calibration, "triples")? != 600
    {
        return Err("calibration binding changed".into());
    }

    let mut rho: Vec<&Value> = rows
        .iter()
        .filter(|row| row.get("rec").and_then(Value::as_str) == Some("rho"))
        .collect();
    rho.sort_by_key(|row| row.get("i").and_then(Value::as_u64));
    let indices: Vec<u64> = rho
        .iter()
        .map(|row| u64_field(row, "i"))
        .collect::<Result<_, _>>()?;
    if indices != [0, 1, 2] {
        return Err(format!("rho indices are {indices:?}, expected [0, 1, 2]"));
    }
    for row in rho {
        if u64_field(row, "q")? != q
            || u64_field(row, "seed")? != seed
            || u64_field(row, "ell")? != ell
            || u64_field(row, "k")? != target
            || u64_field(row, "k_found")? != target
            || u64_field(row, "batch")? != 8
            || str_field(row, "arm")? != ARM
            || str_field(row, "target_kind")? != "ic"
            || str_field(row, "setup_mode")? != "batched-window2-jumps-walkers"
            || str_field(row, "field_kernel")? != "evaluation5"
            || !bool_field(row, "ok")?
            || !bool_field(row, "count_authoritative")?
            || !bool_field(row, "field_count_authoritative")?
            || !bool_field(row, "native_count_authoritative")?
        {
            return Err("rho binding, correctness, or authority changed".into());
        }
    }

    Ok(json!({
        "schema": "ghs.local-cell-validation/v1",
        "status": "pass",
        "path": path,
        "sha256": format!("{:x}", Sha256::digest(raw)),
        "q": q,
        "seed": seed,
        "ell": ell,
        "target": target,
        "source_revision": REVISION,
        "arm": ARM,
        "rho_indices": [0, 1, 2],
        "rows": 5,
    }))
}

fn run() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    if args.len() != 4 {
        return Err("usage: ghs-local-cell-check CELL.jsonl Q SEED".into());
    }
    let path = Path::new(&args[1]);
    let q = args[2]
        .parse::<u64>()
        .map_err(|error| format!("invalid q: {error}"))?;
    let seed = args[3]
        .parse::<u64>()
        .map_err(|error| format!("invalid seed: {error}"))?;
    let raw = fs::read(path).map_err(|error| format!("cannot read {}: {error}", path.display()))?;
    let result = validate(&raw, path, q, seed)?;
    println!(
        "{}",
        serde_json::to_string_pretty(&result).map_err(|error| error.to_string())?
    );
    Ok(())
}

fn main() {
    if let Err(message) = run() {
        eprintln!("ghs-local-cell-check: refused: {message}");
        process::exit(2);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture(indices: &[u64]) -> Vec<u8> {
        let mut rows = vec![
            json!({"rec":"instance","q":2_097_091,"seed":1,"ell":17,"ic_target":9,"target_policy":"ic-repeat","source_revision":REVISION}),
            json!({"rec":"calibration","q":2_097_091,"seed":1,"triples":600}),
        ];
        rows.extend(indices.iter().map(|index| {
            json!({
                "rec":"rho","q":2_097_091,"seed":1,"ell":17,"i":index,
                "k":9,"k_found":9,"batch":8,"arm":ARM,"target_kind":"ic",
                "setup_mode":"batched-window2-jumps-walkers","field_kernel":"evaluation5",
                "ok":true,"count_authoritative":true,"field_count_authoritative":true,
                "native_count_authoritative":true
            })
        }));
        rows.into_iter()
            .map(|row| serde_json::to_string(&row).unwrap() + "\n")
            .collect::<String>()
            .into_bytes()
    }

    #[test]
    fn accepts_exact_cell() {
        assert!(validate(&fixture(&[0, 1, 2]), Path::new("cell.jsonl"), 2_097_091, 1).is_ok());
    }

    #[test]
    fn refuses_duplicate_index() {
        let error =
            validate(&fixture(&[0, 1, 1]), Path::new("cell.jsonl"), 2_097_091, 1).unwrap_err();
        assert!(error.contains("rho indices"));
    }
}

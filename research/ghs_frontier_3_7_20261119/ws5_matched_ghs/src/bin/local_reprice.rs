//! Native matched-calibration repricer for the local restricted-GHS grid.

use serde_json::{json, Value};
use std::{cmp::Ordering, env, fs, path::Path, process};

const Q_VALUES: [u64; 11] = [
    4_051, 8_191, 16_363, 32_719, 65_479, 131_071, 262_111, 524_287, 1_048_507, 2_097_091,
    4_194_271,
];
const SEEDS: [u64; 3] = [1, 2, 3];
const ARMS: [&str; 8] = ["B0", "S", "L0", "L1", "L", "D", "DL1", "DL"];
const PHASES: [&str; 7] = [
    "fb",
    "relations",
    "matrix",
    "linear_algebra",
    "log_recovery",
    "descent",
    "verify",
];
const REVISION: &str = "1132a0eb649ad49894eb2390a7cfc063af84004b";

fn refuse(message: impl AsRef<str>) -> ! {
    eprintln!("ghs-local-reprice: refused: {}", message.as_ref());
    process::exit(2);
}

fn load_jsonl(path: &Path) -> Vec<Value> {
    let raw = fs::read(path)
        .unwrap_or_else(|error| refuse(format!("cannot read {}: {error}", path.display())));
    raw.split(|byte| *byte == b'\n')
        .enumerate()
        .filter(|(_, line)| !line.iter().all(u8::is_ascii_whitespace))
        .map(|(index, line)| {
            serde_json::from_slice(line).unwrap_or_else(|error| {
                refuse(format!(
                    "{}:{} is not JSON: {error}",
                    path.display(),
                    index + 1
                ))
            })
        })
        .collect()
}

fn u64_field(row: &Value, field: &str) -> u64 {
    row.get(field)
        .and_then(Value::as_u64)
        .unwrap_or_else(|| refuse(format!("missing/non-u64 field {field}")))
}

fn f64_field(row: &Value, field: &str) -> f64 {
    row.get(field)
        .and_then(Value::as_f64)
        .filter(|value| value.is_finite())
        .unwrap_or_else(|| refuse(format!("missing/non-finite numeric field {field}")))
}

fn counter(row: &Value, field: &str) -> u64 {
    match row.get(field) {
        None => 0,
        Some(value) => value
            .as_u64()
            .unwrap_or_else(|| refuse(format!("counter {field} is not u64"))),
    }
}

fn str_field<'a>(row: &'a Value, field: &str) -> &'a str {
    row.get(field)
        .and_then(Value::as_str)
        .unwrap_or_else(|| refuse(format!("missing/non-string field {field}")))
}

fn bool_field(row: &Value, field: &str) -> bool {
    row.get(field)
        .and_then(Value::as_bool)
        .unwrap_or_else(|| refuse(format!("missing/non-bool field {field}")))
}

fn median3(mut values: [f64; 3]) -> f64 {
    values.sort_by(|left, right| left.partial_cmp(right).unwrap_or(Ordering::Equal));
    values[1]
}

fn primary_base_path(evidence: &Path, q: u64, seed: u64) -> std::path::PathBuf {
    let suffix = if q <= 262_111 {
        "primary"
    } else if q <= 1_048_507 {
        "primary_mid"
    } else {
        "primary_high_top"
    };
    evidence.join(format!("q{q}_s{seed}_{suffix}.jsonl"))
}

fn load_primary_cell(evidence: &Path, q: u64, seed: u64) -> (Value, Vec<Value>) {
    let base_path = primary_base_path(evidence, q, seed);
    let base = load_jsonl(&base_path);
    let instances: Vec<&Value> = base
        .iter()
        .filter(|row| row.get("rec").and_then(Value::as_str) == Some("instance"))
        .collect();
    if instances.len() != 1
        || u64_field(instances[0], "q") != q
        || u64_field(instances[0], "seed") != seed
        || str_field(instances[0], "source_revision") != REVISION
    {
        refuse(format!("instance binding changed at q={q}, seed={seed}"));
    }
    let calibrations: Vec<Value> = base
        .iter()
        .filter(|row| row.get("rec").and_then(Value::as_str) == Some("calibration"))
        .cloned()
        .collect();
    if calibrations.len() != 1
        || u64_field(&calibrations[0], "q") != q
        || u64_field(&calibrations[0], "seed") != seed
        || u64_field(&calibrations[0], "triples") != 600
    {
        refuse(format!("calibration census changed at q={q}, seed={seed}"));
    }
    let mut rho: Vec<Value> = base
        .into_iter()
        .filter(|row| row.get("rec").and_then(Value::as_str) == Some("rho"))
        .collect();
    if q <= 262_111 {
        let extension_path = evidence.join(format!("q{q}_s{seed}_primary_extension.jsonl"));
        rho.extend(
            load_jsonl(&extension_path)
                .into_iter()
                .filter(|row| row.get("rec").and_then(Value::as_str) == Some("rho")),
        );
    }
    rho.sort_by_key(|row| u64_field(row, "i"));
    let expected_indices: &[u64] = if q <= 262_111 {
        &[0, 1, 2, 3, 4]
    } else {
        &[0, 1, 2]
    };
    let indices: Vec<u64> = rho.iter().map(|row| u64_field(row, "i")).collect();
    if indices != expected_indices
        || rho.iter().any(|row| {
            u64_field(row, "q") != q
                || u64_field(row, "seed") != seed
                || str_field(row, "arm") != "strong-b8-mul5-walker-table"
                || !bool_field(row, "ok")
                || u64_field(row, "k") != u64_field(row, "k_found")
        })
    {
        refuse(format!(
            "rho census/correctness changed at q={q}, seed={seed}"
        ));
    }
    (calibrations[0].clone(), rho)
}

fn calibrations(evidence: &Path, q_values: &[u64]) -> Vec<Value> {
    q_values
        .iter()
        .map(|q| {
            let rows: [Value; 3] =
                std::array::from_fn(|index| load_primary_cell(evidence, *q, SEEDS[index]).0);
            json!({
                "q": q,
                "r_inv": median3(rows.each_ref().map(|row| f64_field(row, "r_inv"))),
                "r_lmul": median3(rows.each_ref().map(|row| f64_field(row, "r_lmul"))),
            })
        })
        .collect()
}

fn price(base: f64, band_ops: u64, r_inv: f64, weight: f64) -> f64 {
    base + weight * (56.0 + r_inv) * band_ops as f64
}

fn primary_rows(evidence: &Path, q_values: &[u64]) -> Vec<Value> {
    let calibration = calibrations(evidence, q_values);
    let mut output = Vec::new();
    for &q in q_values {
        let fixed = calibration
            .iter()
            .find(|row| u64_field(row, "q") == q)
            .unwrap_or_else(|| refuse("fixed-q calibration missing"));
        let r_inv = f64_field(fixed, "r_inv");
        let r_lmul = f64_field(fixed, "r_lmul");
        for seed in SEEDS {
            let (_, rows) = load_primary_cell(evidence, q, seed);
            for row in rows {
                let mul = ["setup.fq_mul", "walk.fq_mul", "verify.fq_mul"]
                    .iter()
                    .map(|field| counter(&row, field))
                    .sum::<u64>();
                let inv = ["setup.fq_inv", "walk.fq_inv", "verify.fq_inv"]
                    .iter()
                    .map(|field| counter(&row, field))
                    .sum::<u64>();
                let lmul = ["setup_native.scalar_mul", "walk_native.scalar_mul"]
                    .iter()
                    .map(|field| counter(&row, field))
                    .sum::<u64>();
                let band_ops = [
                    "setup_native.canon",
                    "setup_native.lookahead_test",
                    "setup_native.dp",
                    "setup_native.table",
                    "setup_native.cycle_cmp",
                    "walk_native.canon",
                    "walk_native.lookahead_test",
                    "walk_native.dp",
                    "walk_native.table",
                    "walk_native.cycle_cmp",
                ]
                .iter()
                .map(|field| counter(&row, field))
                .sum::<u64>();
                let base = mul as f64 + r_inv * inv as f64 + r_lmul * lmul as f64;
                let ell = u64_field(&row, "ell");
                let steps = u64_field(&row, "steps");
                output.push(json!({
                    "q": q,
                    "seed": seed,
                    "i": u64_field(&row, "i"),
                    "ell": ell,
                    "arm": str_field(&row, "arm"),
                    "ok": bool_field(&row, "ok"),
                    "steps": steps,
                    "steps_over_sqrt_ell": steps as f64 / (ell as f64).sqrt(),
                    "wall_s": f64_field(&row, "wall_s"),
                    "r_inv": r_inv,
                    "r_lmul": r_lmul,
                    "band_ops": band_ops,
                    "meq_w0": price(base, band_ops, r_inv, 0.0),
                    "meq_w01": price(base, band_ops, r_inv, 0.1),
                    "meq_w1": price(base, band_ops, r_inv, 1.0),
                }));
            }
        }
    }
    output
}

fn expected_arms(q: u64) -> &'static [&'static str] {
    if q == 4_194_271 {
        &ARMS[1..]
    } else {
        &ARMS
    }
}

fn ic_rows(evidence: &Path, units: &Path, q_values: &[u64]) -> Vec<Value> {
    let calibration = calibrations(evidence, q_values);
    let mut output = Vec::new();
    for &q in q_values {
        let fixed = calibration
            .iter()
            .find(|row| u64_field(row, "q") == q)
            .unwrap_or_else(|| refuse("fixed-q calibration missing"));
        let r_inv = f64_field(fixed, "r_inv");
        let r_lmul = f64_field(fixed, "r_lmul");
        for seed in SEEDS {
            let mut raw = load_jsonl(&units.join(format!("ic_{q}_{seed}_SD.jsonl")));
            if expected_arms(q).contains(&"B0") {
                raw.extend(load_jsonl(&units.join(format!("ic_{q}_{seed}_B0.jsonl"))));
            }
            for arm in expected_arms(q) {
                let attempts: Vec<&Value> = raw
                    .iter()
                    .filter(|row| {
                        row.get("rec").and_then(Value::as_str) == Some("ic")
                            && row.get("arm").and_then(Value::as_str) == Some(*arm)
                    })
                    .collect();
                if attempts.is_empty() || !attempts.iter().any(|row| bool_field(row, "ok")) {
                    refuse(format!(
                        "IC arm has no successful attempt q={q}, seed={seed}, arm={arm}"
                    ));
                }
                let ell = u64_field(attempts[0], "ell");
                if attempts.iter().any(|row| {
                    u64_field(row, "q") != q
                        || u64_field(row, "seed") != seed
                        || u64_field(row, "ell") != ell
                }) {
                    refuse(format!("IC binding changed q={q}, seed={seed}, arm={arm}"));
                }
                let phase_sum = |counter_name: &str| -> u64 {
                    attempts
                        .iter()
                        .flat_map(|row| {
                            PHASES
                                .iter()
                                .map(move |phase| counter(row, &format!("{phase}.{counter_name}")))
                        })
                        .sum()
                };
                let mul = phase_sum("mul");
                let inv = phase_sum("inv");
                let lmul = phase_sum("lmul");
                let band_ops = phase_sum("hash") + phase_sum("cmp");
                let base = mul as f64 + r_inv * inv as f64 + r_lmul * lmul as f64;
                let w0 = price(base, band_ops, r_inv, 0.0);
                let w01 = price(base, band_ops, r_inv, 0.1);
                let w1 = price(base, band_ops, r_inv, 1.0);
                let sqrt_ell = (ell as f64).sqrt();
                output.push(json!({
                    "q": q,
                    "seed": seed,
                    "arm": arm,
                    "ell": ell,
                    "attempts": attempts.len(),
                    "success": true,
                    "r_inv": r_inv,
                    "r_lmul": r_lmul,
                    "mul": mul,
                    "inv": inv,
                    "lmul": lmul,
                    "band_ops": band_ops,
                    "meq_w0": w0,
                    "meq_w01": w01,
                    "meq_w1": w1,
                    "s_w0": w0 / sqrt_ell,
                    "s_w01": w01 / sqrt_ell,
                    "s_w1": w1 / sqrt_ell,
                }));
            }
        }
    }
    output
}

fn print_jsonl(rows: Vec<Value>) {
    for row in rows {
        println!(
            "{}",
            serde_json::to_string(&row).unwrap_or_else(|error| refuse(error.to_string()))
        );
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    match args.as_slice() {
        [_, mode, evidence] if mode == "calibrations" => {
            println!(
                "{}",
                serde_json::to_string_pretty(&calibrations(Path::new(evidence), &Q_VALUES))
                    .unwrap_or_else(|error| refuse(error.to_string()))
            );
        }
        [_, mode, evidence] if mode == "calibrations-low-mid" => {
            println!(
                "{}",
                serde_json::to_string_pretty(&calibrations(Path::new(evidence), &Q_VALUES[..9]))
                    .unwrap_or_else(|error| refuse(error.to_string()))
            );
        }
        [_, mode, evidence] if mode == "primary" => {
            print_jsonl(primary_rows(Path::new(evidence), &Q_VALUES));
        }
        [_, mode, evidence] if mode == "primary-low-mid" => {
            print_jsonl(primary_rows(Path::new(evidence), &Q_VALUES[..9]));
        }
        [_, mode, evidence, units] if mode == "ic" => {
            print_jsonl(ic_rows(Path::new(evidence), Path::new(units), &Q_VALUES));
        }
        [_, mode, evidence, units] if mode == "ic-low-mid" => {
            print_jsonl(ic_rows(
                Path::new(evidence),
                Path::new(units),
                &Q_VALUES[..9],
            ));
        }
        _ => refuse(
            "usage: ghs-local-reprice calibrations[-low-mid]|primary[-low-mid] EVIDENCE_DIR | ic[-low-mid] EVIDENCE_DIR UNITS_DIR",
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn median_is_order_independent() {
        assert_eq!(median3([3.0, 1.0, 2.0]), 2.0);
        assert_eq!(median3([2.0, 3.0, 1.0]), 2.0);
    }

    #[test]
    fn top_archive_omission_is_explicit() {
        assert_eq!(expected_arms(4_194_271), &ARMS[1..]);
        assert_eq!(expected_arms(2_097_091), &ARMS);
    }
}

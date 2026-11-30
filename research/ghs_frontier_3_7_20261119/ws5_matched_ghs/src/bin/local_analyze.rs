//! Strict native reducer for the non-AWS restricted-GHS local continuation.

use serde_json::{json, Map, Value};
use sha2::{Digest, Sha256};
use std::{cmp::Ordering, env, fs, path::Path, process};

const Q_VALUES: [u64; 11] = [
    4_051, 8_191, 16_363, 32_719, 65_479, 131_071, 262_111, 524_287, 1_048_507, 2_097_091,
    4_194_271,
];
const SEEDS: [u64; 3] = [1, 2, 3];
const ARMS: [&str; 8] = ["B0", "S", "L0", "L1", "L", "D", "DL1", "DL"];
const WEIGHTS: [(&str, &str); 3] = [("w0", "meq_w0"), ("w01", "meq_w01"), ("w1", "meq_w1")];
const BOOTSTRAPS: usize = 10_000;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum GridMode {
    LowMid,
    Full,
}

impl GridMode {
    fn q_values(self) -> &'static [u64] {
        match self {
            Self::LowMid => &Q_VALUES[..9],
            Self::Full => &Q_VALUES,
        }
    }

    fn expected_ic_arms(self, q: u64) -> &'static [&'static str] {
        if self == Self::Full && q == 4_194_271 {
            // The frozen archive contains no B0 unit at the top size. This is
            // an explicit historical omission, not an imputed failure or zero.
            &ARMS[1..]
        } else {
            &ARMS
        }
    }
}

struct Input {
    rows: Vec<Value>,
    sha256: String,
}

struct SplitMix64(u64);

impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

fn refuse(message: impl AsRef<str>) -> ! {
    eprintln!("ghs-local-analyze: refused: {}", message.as_ref());
    process::exit(2);
}

fn load_jsonl(path: &Path) -> Result<Input, String> {
    let raw = fs::read(path).map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    let mut rows = Vec::new();
    for (index, line) in raw.split(|byte| *byte == b'\n').enumerate() {
        if line.iter().all(u8::is_ascii_whitespace) {
            continue;
        }
        rows.push(
            serde_json::from_slice(line)
                .map_err(|e| format!("{}:{} is not JSON: {e}", path.display(), index + 1))?,
        );
    }
    Ok(Input {
        rows,
        sha256: format!("{:x}", Sha256::digest(&raw)),
    })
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

// Faithful finite-input port of CPython's math.fsum partials algorithm. Exact
// parity matters here because the frozen predecessor reducer used math.fsum.
fn fsum(values: impl IntoIterator<Item = f64>) -> (f64, u64) {
    let mut partials = Vec::<f64>::new();
    let mut count = 0_u64;
    for mut x in values {
        count += 1;
        let mut index = 0;
        for scan in 0..partials.len() {
            let mut y = partials[scan];
            if x.abs() < y.abs() {
                std::mem::swap(&mut x, &mut y);
            }
            let high = x + y;
            let low = y - (high - x);
            if low != 0.0 {
                partials[index] = low;
                index += 1;
            }
            x = high;
        }
        partials.truncate(index);
        partials.push(x);
    }

    let mut high = 0.0;
    if let Some(mut x) = partials.pop() {
        high = x;
        while let Some(y) = partials.pop() {
            x = high;
            high = x + y;
            let low = y - (high - x);
            if low != 0.0 {
                if partials
                    .last()
                    .is_some_and(|next| low.is_sign_negative() == next.is_sign_negative())
                {
                    let doubled = low * 2.0;
                    let rounded = high + doubled;
                    if doubled == rounded - high {
                        high = rounded;
                    }
                }
                break;
            }
        }
    }
    (high, count)
}

fn mean(values: impl IntoIterator<Item = f64>) -> f64 {
    let (sum, count) = fsum(values);
    if count == 0 {
        refuse("mean of empty collection");
    }
    sum / count as f64
}

fn percentile(mut values: Vec<f64>, index: usize) -> f64 {
    values.sort_by(|a, b| a.partial_cmp(b).unwrap_or(Ordering::Equal));
    values[index]
}

fn rows_for(rows: &[Value], q: u64, seed: Option<u64>) -> Vec<&Value> {
    rows.iter()
        .filter(|row| {
            u64_field(row, "q") == q && seed.is_none_or(|wanted| u64_field(row, "seed") == wanted)
        })
        .collect()
}

fn exact_census(primary: &[Value], ic: &[Value], diagnostics: &[Value]) -> GridMode {
    let mode = match (primary.len(), ic.len()) {
        (123, 216) => GridMode::LowMid,
        (141, 261) => GridMode::Full,
        (primary_count, ic_count) => refuse(format!(
            "unsupported primary/IC census {primary_count}/{ic_count}; expected 123/216 or 141/261"
        )),
    };
    if diagnostics.len() != 27 {
        refuse(format!(
            "diagnostic census is {}, expected 27",
            diagnostics.len()
        ));
    }

    for &q in mode.q_values() {
        for seed in SEEDS {
            let runs = rows_for(primary, q, Some(seed));
            let mut indices: Vec<u64> = runs.iter().map(|row| u64_field(row, "i")).collect();
            indices.sort_unstable();
            let expected: &[u64] = if q <= 262_111 {
                &[0, 1, 2, 3, 4]
            } else {
                &[0, 1, 2]
            };
            if indices != expected {
                refuse(format!("primary indices incomplete at q={q}, seed={seed}"));
            }
            if runs.iter().any(|row| {
                !bool_field(row, "ok") || str_field(row, "arm") != "strong-b8-mul5-walker-table"
            }) {
                refuse(format!(
                    "primary correctness/arm failure at q={q}, seed={seed}"
                ));
            }

            let units = rows_for(ic, q, Some(seed));
            let mut arms: Vec<&str> = units.iter().map(|row| str_field(row, "arm")).collect();
            arms.sort_unstable();
            let mut expected_arms = mode.expected_ic_arms(q).to_vec();
            expected_arms.sort_unstable();
            if arms != expected_arms || units.iter().any(|row| !bool_field(row, "success")) {
                refuse(format!(
                    "IC coverage/correctness failure at q={q}, seed={seed}"
                ));
            }
        }
    }

    let expected = [
        "old-neg",
        "strong-b4-mul5-walker-table",
        "strong-b16-mul5-walker-table",
    ];
    for q in [4_051, 65_479, 262_111] {
        for seed in SEEDS {
            let rows = rows_for(diagnostics, q, Some(seed));
            let mut arms: Vec<&str> = rows.iter().map(|row| str_field(row, "arm")).collect();
            arms.sort_unstable();
            let mut expected_arms = expected.to_vec();
            expected_arms.sort_unstable();
            if arms != expected_arms || rows.iter().any(|row| !bool_field(row, "ok")) {
                refuse(format!(
                    "diagnostic coverage/correctness failure at q={q}, seed={seed}"
                ));
            }
        }
    }
    mode
}

fn build_result(paths: [&str; 3], primary: &Input, ic: &Input, diagnostics: &Input) -> Value {
    let mode = exact_census(&primary.rows, &ic.rows, &diagnostics.rows);
    let mut sizes = Vec::new();
    let mut every_upper_below_one = true;
    let mut every_step_gate = true;

    for &q in mode.q_values() {
        let primary_q = rows_for(&primary.rows, q, None);
        let mut rho_seed = [[0.0_f64; 3]; 3];
        let mut steps_by_seed = [0.0_f64; 3];
        for (seed_index, seed) in SEEDS.iter().enumerate() {
            let seed_rows: Vec<&Value> = primary_q
                .iter()
                .copied()
                .filter(|row| u64_field(row, "seed") == *seed)
                .collect();
            for (weight_index, (_, field)) in WEIGHTS.iter().enumerate() {
                rho_seed[seed_index][weight_index] =
                    mean(seed_rows.iter().map(|row| f64_field(row, field)));
            }
            steps_by_seed[seed_index] = mean(
                seed_rows
                    .iter()
                    .map(|row| f64_field(row, "steps_over_sqrt_ell")),
            );
        }
        let mean_steps = mean(steps_by_seed);
        let step_gate = (0.75..=1.15).contains(&mean_steps);
        every_step_gate &= step_gate;

        let mut weight_rows = Vec::new();
        for (weight_index, (weight, field)) in WEIGHTS.iter().enumerate() {
            let mut arm_means: Vec<(f64, &str)> = mode
                .expected_ic_arms(q)
                .iter()
                .map(|arm| {
                    let values: Vec<f64> = ic
                        .rows
                        .iter()
                        .filter(|row| u64_field(row, "q") == q && str_field(row, "arm") == *arm)
                        .map(|row| f64_field(row, field))
                        .collect();
                    if values.len() != 3 {
                        refuse(format!("IC seed census changed at q={q}, arm={arm}"));
                    }
                    (mean(values), *arm)
                })
                .collect();
            arm_means.sort_by(|left, right| {
                left.0
                    .partial_cmp(&right.0)
                    .unwrap_or(Ordering::Equal)
                    .then_with(|| left.1.cmp(right.1))
            });
            let selected = arm_means[0].1;
            let ic_seed: [f64; 3] = std::array::from_fn(|seed_index| {
                let seed = SEEDS[seed_index];
                let row = ic.rows.iter().find(|row| {
                    u64_field(row, "q") == q
                        && u64_field(row, "seed") == seed
                        && str_field(row, "arm") == selected
                });
                f64_field(
                    row.unwrap_or_else(|| refuse("selected IC row missing")),
                    field,
                )
            });
            let point = mean(ic_seed) / mean(rho_seed.map(|row| row[weight_index]));
            let mut rng = SplitMix64(0x4748_534C_4F43_414C ^ q ^ ((weight_index as u64) << 48));
            let mut samples = Vec::with_capacity(BOOTSTRAPS);
            for _ in 0..BOOTSTRAPS {
                let drawn = [
                    rng.below(3) as usize,
                    rng.below(3) as usize,
                    rng.below(3) as usize,
                ];
                samples.push(
                    mean(drawn.map(|index| ic_seed[index]))
                        / mean(drawn.map(|index| rho_seed[index][weight_index])),
                );
            }
            let lower = percentile(samples.clone(), 250);
            let upper = percentile(samples, 9_749);
            if !(lower <= point && point <= upper) {
                refuse(format!(
                    "point lies outside bootstrap interval at q={q}, weight={weight}"
                ));
            }
            every_upper_below_one &= upper < 1.0;
            weight_rows.push(json!({
                "weight": weight,
                "selected_ic_arm": selected,
                "ic_over_rho": point,
                "ci95": [lower, upper],
            }));
        }
        sizes.push(json!({
            "q": q,
            "seed_clusters": 3,
            "rho_repetitions_per_seed": if q <= 262_111 { 5 } else { 3 },
            "rho_mean_steps_over_sqrt_ell": mean_steps,
            "rho_step_interval_pass": step_gate,
            "rho_mean_wall_s_descriptive_only": mean(primary_q.iter().map(|row| f64_field(row, "wall_s"))),
            "weights": weight_rows,
        }));
    }

    let mut diagnostic_rows = Vec::new();
    for q in [4_051, 65_479, 262_111] {
        let reference: Vec<&Value> = primary
            .rows
            .iter()
            .filter(|row| u64_field(row, "q") == q && u64_field(row, "i") == 0)
            .collect();
        let reference_mean = mean(reference.iter().map(|row| f64_field(row, "meq_w0")));
        let mut arms = Vec::new();
        for arm in [
            "old-neg",
            "strong-b4-mul5-walker-table",
            "strong-b16-mul5-walker-table",
        ] {
            let rows: Vec<&Value> = diagnostics
                .rows
                .iter()
                .filter(|row| u64_field(row, "q") == q && str_field(row, "arm") == arm)
                .collect();
            let arm_mean = mean(rows.iter().map(|row| f64_field(row, "meq_w0")));
            arms.push(json!({
                "arm": arm,
                "mean_meq_w0": arm_mean,
                "ratio_to_strong_b8_primary_i0": arm_mean / reference_mean,
                "mean_steps_over_sqrt_ell": mean(rows.iter().map(|row| f64_field(row, "steps_over_sqrt_ell"))),
                "mean_wall_s_descriptive_only": mean(rows.iter().map(|row| f64_field(row, "wall_s"))),
            }));
        }
        diagnostic_rows.push(json!({
            "q": q,
            "strong_b8_primary_i0_mean_meq_w0": reference_mean,
            "arms": arms,
        }));
    }

    let mut inputs = Map::new();
    inputs.insert(paths[0].to_owned(), json!(primary.sha256));
    inputs.insert(paths[1].to_owned(), json!(ic.sha256));
    inputs.insert(paths[2].to_owned(), json!(diagnostics.sha256));
    let all_admission_gates_pass = every_upper_below_one && every_step_gate;
    let (schema, scope, local_disposition, frontier_disposition, limitations) = match mode {
        GridMode::LowMid => (
            "ghs.local-bypass.result/v1",
            "restricted GHS-weak E_0/F_(q^3) low and mid splits only",
            if all_admission_gates_pass {
                "low_and_mid_splits_support_restricted_family_IC_exception"
            } else {
                "low_and_mid_splits_unresolved_by_admission_gate"
            },
            "unchanged_missing_high_top_and_L2",
            vec![
                "Only q=4051 through q=1048507 were run in this local continuation.",
                "Only three independent instance-seed clusters are available per q.",
                "Local wall observations are descriptive and not admissible performance evidence.",
                "The result is specific to the restricted GHS-weak family and does not transfer to generic or standardized curves.",
            ],
        ),
        GridMode::Full => (
            "ghs.local-bypass.result-full/v1",
            "restricted GHS-weak E_0/F_(q^3) complete frozen grid",
            if all_admission_gates_pass {
                "full_local_grid_supports_restricted_family_IC_exception"
            } else {
                "full_local_grid_unresolved_by_admission_gate"
            },
            if all_admission_gates_pass {
                "unchanged_L0_only"
            } else {
                "unchanged_excluded_sizes_and_L2"
            },
            vec![
                "Only three independent instance-seed clusters are available per q.",
                "The frozen archive has no B0 unit at q=4194271; the top-size selection is among the seven archived successful arms.",
                "Local wall observations are descriptive and not admissible performance evidence.",
                "The result is specific to the restricted GHS-weak family and does not transfer to generic or standardized curves.",
            ],
        ),
    };
    json!({
        "schema": schema,
        "scope": scope,
        "evidence_level": "L0-diagnostic-only",
        "leaderboard_eligible": false,
        "can_replace_required_L2": false,
        "wall_time_claim_allowed": false,
        "inputs": inputs,
        "census": {
            "q_values": mode.q_values(),
            "primary_walks": primary.rows.len(),
            "historical_ic_units": ic.rows.len(),
            "diagnostic_walks": diagnostics.rows.len(),
            "bootstrap_clusters": "instance_seed",
            "bootstrap_resamples": BOOTSTRAPS,
            "bootstrap_prng": "splitmix64-v1",
            "primary_estimator": "ratio_of_seed_cluster_means",
        },
        "sizes": sizes,
        "diagnostics": diagnostic_rows,
        "local_disposition": local_disposition,
        "frontier_disposition": frontier_disposition,
        "limitations": limitations,
    })
}

fn run() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    if args.len() != 4 {
        return Err("usage: ghs-local-analyze PRIMARY.jsonl IC.jsonl DIAGNOSTICS.jsonl".into());
    }
    let primary = load_jsonl(Path::new(&args[1]))?;
    let ic = load_jsonl(Path::new(&args[2]))?;
    let diagnostics = load_jsonl(Path::new(&args[3]))?;
    let result = build_result([&args[1], &args[2], &args[3]], &primary, &ic, &diagnostics);
    println!(
        "{}",
        serde_json::to_string_pretty(&result).map_err(|e| e.to_string())?
    );
    Ok(())
}

fn main() {
    if let Err(message) = run() {
        refuse(message);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn splitmix64_matches_frozen_sequence() {
        let mut rng = SplitMix64(0);
        assert_eq!(rng.next(), 0xE220_A839_7B1D_CDAF);
        assert_eq!(rng.next(), 0x6E78_9E6A_A1B9_65F4);
    }

    #[test]
    fn percentile_uses_frozen_integer_indices() {
        let values: Vec<f64> = (0..10_000).rev().map(|value| value as f64).collect();
        assert_eq!(percentile(values.clone(), 250), 250.0);
        assert_eq!(percentile(values, 9_749), 9_749.0);
    }

    #[test]
    fn top_size_declares_archive_omission() {
        assert_eq!(GridMode::Full.expected_ic_arms(4_194_271), &ARMS[1..]);
        assert_eq!(GridMode::Full.expected_ic_arms(2_097_091), &ARMS);
        assert_eq!(GridMode::LowMid.q_values().len(), 9);
        assert_eq!(GridMode::Full.q_values().len(), 11);
    }
}

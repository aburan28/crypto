use std::collections::HashMap;
use std::env;
use std::fs;

const MODULUS: u64 = 2_147_483_647;
const SIDE: usize = 17;
const DEPTHS: [usize; 3] = [2, 4, 8];
const GENERATOR_X: u64 = 1_391_443_431;
const GENERATOR_17_X: u64 = 1_960_828_035;

fn add(left: u64, right: u64) -> u64 {
    let value = left + right;
    if value >= MODULUS {
        value - MODULUS
    } else {
        value
    }
}

fn neg(value: u64) -> u64 {
    if value == 0 {
        0
    } else {
        MODULUS - value
    }
}

fn sub(left: u64, right: u64) -> u64 {
    add(left, neg(right))
}

fn mul(left: u64, right: u64) -> u64 {
    ((left as u128 * right as u128) % MODULUS as u128) as u64
}

fn power(mut base: u64, mut exponent: u64) -> u64 {
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = mul(result, base);
        }
        base = mul(base, base);
        exponent >>= 1;
    }
    result
}

fn inverse(value: u64) -> u64 {
    assert_ne!(value, 0);
    power(value, MODULUS - 2)
}

fn field<'a>(line: &'a str, name: &str) -> Result<&'a str, String> {
    let prefix = format!("{name}=");
    line.split_whitespace()
        .find_map(|piece| piece.strip_prefix(&prefix))
        .ok_or_else(|| format!("missing {name}"))
}

fn parse_coefficients(line: &str) -> Result<Vec<u64>, String> {
    let values = line
        .split_once("coefficients=")
        .ok_or_else(|| "missing coefficients".to_string())?
        .1;
    values
        .split(',')
        .map(|value| {
            let coefficient: u64 = value.parse().map_err(|_| "bad coefficient".to_string())?;
            if coefficient >= MODULUS {
                return Err("coefficient outside field".to_string());
            }
            Ok(coefficient)
        })
        .collect()
}

fn parse_digest(line: &str, name: &str) -> Result<u128, String> {
    u128::from_str_radix(field(line, name)?, 16).map_err(|_| format!("bad {name}"))
}

fn tensor_index(e0: usize, e1: usize, e2: usize, e3: usize) -> usize {
    (((e0 * SIDE + e1) * SIDE + e2) * SIDE) + e3
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct Metrics {
    first_degree: usize,
    first_nonzero: usize,
    first_dimension: usize,
    first_rank: usize,
    first_determinant: u64,
    first_displacement: usize,
    first_digest: u128,
    second_degree: usize,
    second_nonzero: usize,
    second_dimension: usize,
    second_rank: usize,
    second_determinant: u64,
    second_displacement: usize,
    second_digest: u128,
}

#[derive(Clone, Debug)]
struct Record {
    role: String,
    target: String,
    target_x: u64,
    tensor: Vec<u64>,
    first: HashMap<usize, Vec<u64>>,
    second: HashMap<usize, Vec<u64>>,
    metrics: HashMap<usize, Metrics>,
    complete: bool,
}

fn parse_record(path: &str) -> Result<Record, String> {
    let text = fs::read_to_string(path).map_err(|error| error.to_string())?;
    let mut role = None;
    let mut target = None;
    let mut target_x = None;
    let mut tensor = Vec::with_capacity(SIDE.pow(4));
    let mut first = HashMap::new();
    let mut second = HashMap::new();
    let mut metrics = HashMap::new();
    let mut complete = false;
    let mut end_role = None;
    let mut end_target = None;
    let mut metadata_seen = false;
    for line in text.lines() {
        if line.starts_with("META ") {
            if metadata_seen {
                return Err(format!("duplicate metadata in {path}"));
            }
            metadata_seen = true;
            if field(line, "schema")? != "pplus-s5-special-resultant-v1"
                || field(line, "seed_manifest")? != "null"
                || field(line, "cross_target_cache")? != "0"
                || field(line, "root_grid_materialized")? != "0"
                || field(line, "pair_tensor_materialized")? != "0"
                || field(line, "fft_used")? != "0"
                || field(line, "s3_oracle")? != "0"
                || field(line, "zkp")? != "0"
                || field(line, "proof_model")? != "public_replay"
            {
                return Err(format!("metadata rejected in {path}"));
            }
            role = Some(field(line, "role")?.to_string());
            target = Some(field(line, "target")?.to_string());
            target_x = Some(
                field(line, "target_x")?
                    .parse()
                    .map_err(|_| "bad target_x")?,
            );
        } else if line.starts_with("TENSOR ") {
            let e0: usize = field(line, "e0")?.parse().map_err(|_| "bad e0")?;
            let e1: usize = field(line, "e1")?.parse().map_err(|_| "bad e1")?;
            let e2: usize = field(line, "e2")?.parse().map_err(|_| "bad e2")?;
            let e3: usize = field(line, "e3")?.parse().map_err(|_| "bad e3")?;
            if [e0, e1, e2, e3].iter().any(|&exponent| exponent >= SIDE) {
                return Err(format!("tensor exponent out of range in {path}"));
            }
            if tensor_index(e0, e1, e2, e3) != tensor.len() {
                return Err(format!("tensor order mismatch in {path}"));
            }
            let coefficient: u64 = field(line, "coefficient")?
                .parse()
                .map_err(|_| "bad tensor value")?;
            if coefficient >= MODULUS {
                return Err(format!("tensor value outside field in {path}"));
            }
            tensor.push(coefficient);
        } else if line.starts_with("DEPTH ") || line.starts_with("VERIFY_DEPTH ") {
            let modulus_degree = field(line, "M")?.parse().map_err(|_| "bad M")?;
            if metrics
                .insert(
                    modulus_degree,
                    Metrics {
                        first_degree: field(line, "first_degree")?
                            .parse()
                            .map_err(|_| "bad first degree")?,
                        first_nonzero: field(line, "first_nonzero")?
                            .parse()
                            .map_err(|_| "bad first nonzero count")?,
                        first_dimension: field(line, "first_dimension")?
                            .parse()
                            .map_err(|_| "bad first dimension")?,
                        first_rank: field(line, "first_rank")?
                            .parse()
                            .map_err(|_| "bad first rank")?,
                        first_determinant: field(line, "first_determinant")?
                            .parse()
                            .map_err(|_| "bad first determinant")?,
                        first_displacement: field(line, "first_displacement")?
                            .parse()
                            .map_err(|_| "bad first displacement")?,
                        first_digest: parse_digest(line, "first_digest")?,
                        second_degree: field(line, "second_degree")?
                            .parse()
                            .map_err(|_| "bad second degree")?,
                        second_nonzero: field(line, "second_nonzero")?
                            .parse()
                            .map_err(|_| "bad second nonzero count")?,
                        second_dimension: field(line, "second_dimension")?
                            .parse()
                            .map_err(|_| "bad second dimension")?,
                        second_rank: field(line, "second_rank")?
                            .parse()
                            .map_err(|_| "bad second rank")?,
                        second_determinant: field(line, "second_determinant")?
                            .parse()
                            .map_err(|_| "bad second determinant")?,
                        second_displacement: field(line, "second_displacement")?
                            .parse()
                            .map_err(|_| "bad second displacement")?,
                        second_digest: parse_digest(line, "second_digest")?,
                    },
                )
                .is_some()
            {
                return Err(format!("duplicate metrics in {path}"));
            }
        } else if line.starts_with("FIRST ") || line.starts_with("FIRST_VERIFY ") {
            let modulus_degree = field(line, "M")?.parse().map_err(|_| "bad first M")?;
            if first
                .insert(modulus_degree, parse_coefficients(line)?)
                .is_some()
            {
                return Err(format!("duplicate first coefficients in {path}"));
            }
        } else if line.starts_with("SECOND ") || line.starts_with("SECOND_VERIFY ") {
            let modulus_degree = field(line, "M")?.parse().map_err(|_| "bad second M")?;
            if second
                .insert(modulus_degree, parse_coefficients(line)?)
                .is_some()
            {
                return Err(format!("duplicate second coefficients in {path}"));
            }
        } else if line.starts_with("END ") {
            if complete || field(line, "exact_internal")? != "1" {
                return Err(format!("candidate end marker rejected in {path}"));
            }
            complete = true;
            end_role = Some("candidate");
            end_target = Some(field(line, "target")?.to_string());
        } else if line.starts_with("VERIFY_END ") {
            if complete
                || field(line, "tensor_match")? != "1"
                || field(line, "coefficient_match")? != "1"
                || field(line, "rank_match")? != "1"
                || field(line, "candidate_counter_consistency")? != "1"
                || field(line, "errors")? != "0"
                || field(line, "exactness_ok")? != "1"
            {
                return Err(format!("verifier end marker rejected in {path}"));
            }
            complete = true;
            end_role = Some("verifier");
            end_target = Some(field(line, "target")?.to_string());
        }
    }
    if !metadata_seen || tensor.len() != SIDE.pow(4) || !complete {
        return Err(format!("incomplete tensor in {path}"));
    }
    let role = role.ok_or_else(|| format!("missing role in {path}"))?;
    let target = target.ok_or_else(|| format!("missing target in {path}"))?;
    if end_role != Some(role.as_str()) || end_target.as_deref() != Some(target.as_str()) {
        return Err(format!("end marker mismatch in {path}"));
    }
    if first.len() != DEPTHS.len() || second.len() != DEPTHS.len() || metrics.len() != DEPTHS.len()
    {
        return Err(format!("unexpected depth set in {path}"));
    }
    for modulus_degree in DEPTHS {
        if first
            .get(&modulus_degree)
            .is_none_or(|values| values.len() != 16 * modulus_degree + 1)
            || second
                .get(&modulus_degree)
                .is_none_or(|values| values.len() != 16 * modulus_degree * modulus_degree + 1)
            || !metrics.contains_key(&modulus_degree)
        {
            return Err(format!("depth shape mismatch in {path}"));
        }
    }
    Ok(Record {
        role,
        target,
        target_x: target_x.ok_or_else(|| format!("missing target_x in {path}"))?,
        tensor,
        first,
        second,
        metrics,
        complete,
    })
}

fn reverse_pivot_rank_and_determinant(coefficients: &[u64], dimension: usize) -> (usize, u64) {
    let mut matrix = vec![vec![0; dimension]; dimension];
    for row in 0..dimension {
        matrix[row][..dimension].copy_from_slice(&coefficients[row..(dimension + row)]);
    }
    let mut rank = 0;
    let mut determinant = 1;
    let mut odd_swaps = false;
    for column in 0..dimension {
        let Some(pivot) = (rank..dimension)
            .rev()
            .find(|&row| matrix[row][column] != 0)
        else {
            continue;
        };
        if pivot != rank {
            matrix.swap(pivot, rank);
            odd_swaps = !odd_swaps;
        }
        let pivot_value = matrix[rank][column];
        determinant = mul(determinant, pivot_value);
        let scale = inverse(pivot_value);
        for entry in &mut matrix[rank][column..] {
            *entry = mul(*entry, scale);
        }
        for row in rank + 1..dimension {
            let factor = matrix[row][column];
            if factor == 0 {
                continue;
            }
            for index in column..dimension {
                matrix[row][index] = sub(matrix[row][index], mul(factor, matrix[rank][index]));
            }
        }
        rank += 1;
        if rank == dimension {
            break;
        }
    }
    if rank != dimension {
        determinant = 0;
    } else if odd_swaps {
        determinant = neg(determinant);
    }
    (rank, determinant)
}

fn displacement_rank(coefficients: &[u64], dimension: usize) -> usize {
    if dimension <= 1 {
        return 0;
    }
    if coefficients[..dimension - 1]
        .iter()
        .all(|&value| value == 0)
    {
        0
    } else {
        2
    }
}

fn digest(values: &[u64]) -> u128 {
    let mut state = 0x6a09e667f3bcc908bb67ae8584caa73bu128;
    for (index, &value) in values.iter().enumerate() {
        state ^= value as u128;
        state = state.rotate_left(17).wrapping_mul(0x100000001b3);
        state ^= index as u128;
        state = state.rotate_left(11).wrapping_mul(0x9e3779b185ebca87);
    }
    state
}

fn exact_degree(coefficients: &[u64]) -> usize {
    coefficients
        .iter()
        .rposition(|&value| value != 0)
        .unwrap_or(0)
}

#[derive(Clone, Copy, Debug)]
struct PairSummary {
    all_full: bool,
    subfour_lead: bool,
}

fn classify(
    generator: PairSummary,
    generator_17: PairSummary,
    dimension_ratios_four: bool,
) -> Result<&'static str, &'static str> {
    if generator.all_full && generator_17.all_full && dimension_ratios_four {
        Ok("SECOND_GENERATOR_BASE4_STOP")
    } else if generator.subfour_lead || generator_17.subfour_lead {
        Ok("SPECIAL_RESULTANT_GENERATOR_LEAD")
    } else {
        Err("INVALID_STOP: rank pattern meets neither frozen outcome")
    }
}

fn compare_pair(candidate: &Record, verifier: &Record) -> Result<PairSummary, String> {
    if candidate.role != "candidate" || verifier.role != "verifier" {
        return Err("role mismatch".to_string());
    }
    if !candidate.complete || !verifier.complete {
        return Err("incomplete record".to_string());
    }
    if candidate.target != verifier.target || candidate.target_x != verifier.target_x {
        return Err("target mismatch".to_string());
    }
    if candidate.tensor != verifier.tensor {
        return Err(format!("tensor mismatch for {}", candidate.target));
    }

    let mut second_ranks = [0usize; DEPTHS.len()];
    for (depth_index, modulus_degree) in DEPTHS.into_iter().enumerate() {
        let candidate_first = candidate
            .first
            .get(&modulus_degree)
            .ok_or_else(|| "candidate first coefficients missing".to_string())?;
        let verifier_first = verifier
            .first
            .get(&modulus_degree)
            .ok_or_else(|| "verifier first coefficients missing".to_string())?;
        let candidate_second = candidate
            .second
            .get(&modulus_degree)
            .ok_or_else(|| "candidate second coefficients missing".to_string())?;
        let verifier_second = verifier
            .second
            .get(&modulus_degree)
            .ok_or_else(|| "verifier second coefficients missing".to_string())?;
        if candidate_first != verifier_first || candidate_second != verifier_second {
            return Err(format!("coefficient mismatch at M={modulus_degree}"));
        }
        let candidate_metrics = candidate
            .metrics
            .get(&modulus_degree)
            .ok_or_else(|| "candidate metrics missing".to_string())?;
        let verifier_metrics = verifier
            .metrics
            .get(&modulus_degree)
            .ok_or_else(|| "verifier metrics missing".to_string())?;
        let first_dimension = 8 * modulus_degree;
        let second_dimension = 8 * modulus_degree * modulus_degree;
        let (first_rank, first_determinant) =
            reverse_pivot_rank_and_determinant(candidate_first, first_dimension);
        let (second_rank, second_determinant) =
            reverse_pivot_rank_and_determinant(candidate_second, second_dimension);
        let observed = Metrics {
            first_degree: exact_degree(candidate_first),
            first_nonzero: candidate_first.iter().filter(|&&value| value != 0).count(),
            first_dimension,
            first_rank,
            first_determinant,
            first_displacement: displacement_rank(candidate_first, first_dimension),
            first_digest: digest(candidate_first),
            second_degree: exact_degree(candidate_second),
            second_nonzero: candidate_second.iter().filter(|&&value| value != 0).count(),
            second_dimension,
            second_rank,
            second_determinant,
            second_displacement: displacement_rank(candidate_second, second_dimension),
            second_digest: digest(candidate_second),
        };
        if candidate_metrics != verifier_metrics || candidate_metrics != &observed {
            return Err(format!("metric certificate mismatch at M={modulus_degree}"));
        }
        second_ranks[depth_index] = second_rank;
        println!(
            "TARGET target={} M={} tensor_digest={:032x} first_digest={:032x} first_degree={} first_nonzero={} first_dimension={} first_rank={} first_determinant={} first_displacement={} second_digest={:032x} second_degree={} second_nonzero={} second_dimension={} second_rank={} second_determinant={} second_displacement={} coefficient_match=1 metric_match=1",
            candidate.target,
            modulus_degree,
            digest(&candidate.tensor),
            observed.first_digest,
            observed.first_degree,
            observed.first_nonzero,
            observed.first_dimension,
            observed.first_rank,
            observed.first_determinant,
            observed.first_displacement,
            observed.second_digest,
            observed.second_degree,
            observed.second_nonzero,
            observed.second_dimension,
            observed.second_rank,
            observed.second_determinant,
            observed.second_displacement
        );
    }
    let dimensions = DEPTHS.map(|modulus_degree| 8 * modulus_degree * modulus_degree);
    let all_full = second_ranks
        .iter()
        .zip(dimensions)
        .all(|(&rank, dimension)| rank == dimension);
    let below_full = second_ranks
        .iter()
        .zip(dimensions)
        .any(|(&rank, dimension)| rank < dimension);
    let strict_subfour = second_ranks.windows(2).all(|pair| pair[1] < 4 * pair[0]);
    Ok(PairSummary {
        all_full,
        subfour_lead: below_full && strict_subfour,
    })
}

fn main() -> Result<(), String> {
    let arguments: Vec<String> = env::args().collect();
    if arguments.len() != 5 {
        return Err(
            "usage: special-resultant-analyze CANDIDATE_G VERIFIER_G CANDIDATE_G17 VERIFIER_G17"
                .to_string(),
        );
    }
    let candidate_g = parse_record(&arguments[1])?;
    let verifier_g = parse_record(&arguments[2])?;
    let candidate_g17 = parse_record(&arguments[3])?;
    let verifier_g17 = parse_record(&arguments[4])?;
    if candidate_g.target != "g"
        || candidate_g.target_x != GENERATOR_X
        || candidate_g17.target != "g17"
        || candidate_g17.target_x != GENERATOR_17_X
    {
        return Err("analyzer target order mismatch".to_string());
    }
    let summary_g = compare_pair(&candidate_g, &verifier_g)?;
    let summary_g17 = compare_pair(&candidate_g17, &verifier_g17)?;
    let target_separation = candidate_g.tensor != candidate_g17.tensor;
    if !target_separation {
        return Err("target tensors unexpectedly equal".to_string());
    }

    let dimensions: Vec<_> = DEPTHS
        .iter()
        .map(|modulus_degree| 8 * modulus_degree * modulus_degree)
        .collect();
    let ratios_four = dimensions.windows(2).all(|pair| pair[1] == 4 * pair[0]);
    let verdict = classify(summary_g, summary_g17, ratios_four).map_err(str::to_string)?;
    println!(
        "ANALYSIS schema=pplus-s5-special-resultant-v1 verdict={verdict} exactness_ok=1 errors=0 targets_separate={} second_full_g={} second_full_g17={} frozen_rank_growth_lt_4_g={} frozen_rank_growth_lt_4_g17={} second_dimension_ratios_four={} recurrence_rho_lt_4=0 algorithm_pass=0 witness_miss_complete=0 seed_manifest=null cross_target_cache=0 pair_tensor_materialized=0 root_grid_materialized=0 zkp=0 proof_model=public_replay",
        usize::from(target_separation),
        usize::from(summary_g.all_full),
        usize::from(summary_g17.all_full),
        usize::from(summary_g.subfour_lead),
        usize::from(summary_g17.subfour_lead),
        usize::from(ratios_four)
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reverse_pivot_determinant_handles_swap() {
        let coefficients = vec![0, 1, 0];
        let (rank, determinant) = reverse_pivot_rank_and_determinant(&coefficients, 2);
        assert_eq!(rank, 2);
        assert_eq!(determinant, neg(1));
    }

    #[test]
    fn hankel_displacement_boundary_has_rank_two() {
        assert_eq!(displacement_rank(&[1, 2, 3], 2), 2);
        assert_eq!(displacement_rank(&[0, 0, 3], 2), 0);
    }

    #[test]
    fn frozen_outcome_classifier_requires_its_full_gate() {
        let full = PairSummary {
            all_full: true,
            subfour_lead: false,
        };
        let lead = PairSummary {
            all_full: false,
            subfour_lead: true,
        };
        let neither = PairSummary {
            all_full: false,
            subfour_lead: false,
        };
        assert_eq!(
            classify(full, full, true),
            Ok("SECOND_GENERATOR_BASE4_STOP")
        );
        assert_eq!(
            classify(lead, neither, true),
            Ok("SPECIAL_RESULTANT_GENERATOR_LEAD")
        );
        assert!(classify(full, full, false).is_err());
        assert!(classify(neither, neither, true).is_err());
    }
}

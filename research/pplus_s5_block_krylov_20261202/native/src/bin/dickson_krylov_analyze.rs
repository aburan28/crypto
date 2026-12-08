use std::collections::BTreeMap;
use std::env;
use std::fs;

const P: u64 = 2_147_483_647;
const DEPTHS: [usize; 3] = [2, 4, 8];

fn add(a: u64, b: u64) -> u64 {
    let sum = a + b;
    if sum >= P {
        sum - P
    } else {
        sum
    }
}

fn mul(a: u64, b: u64) -> u64 {
    ((a as u128 * b as u128) % P as u128) as u64
}

fn fields(line: &str) -> BTreeMap<String, String> {
    line.split_whitespace()
        .skip(1)
        .filter_map(|part| part.split_once('='))
        .map(|(key, value)| (key.to_string(), value.to_string()))
        .collect()
}

fn usize_field(map: &BTreeMap<String, String>, name: &str) -> Result<usize, String> {
    map.get(name)
        .ok_or_else(|| format!("missing {name}"))?
        .parse()
        .map_err(|_| format!("bad {name}"))
}

fn u128_field(map: &BTreeMap<String, String>, name: &str) -> Result<u128, String> {
    map.get(name)
        .ok_or_else(|| format!("missing {name}"))?
        .parse()
        .map_err(|_| format!("bad {name}"))
}

fn parse_u64_list(value: &str) -> Result<Vec<u64>, String> {
    if value.is_empty() {
        return Ok(Vec::new());
    }
    value
        .split(',')
        .map(|part| part.parse().map_err(|_| "bad field list".to_string()))
        .collect()
}

#[derive(Clone)]
struct Depth {
    fields: BTreeMap<String, String>,
    mu: Vec<u64>,
    trace: Vec<u64>,
    power_rank_line: String,
    block_line: String,
    offdiag_line: String,
    witness_line: String,
    control_line: String,
}

#[derive(Clone)]
struct Record {
    role: String,
    target: String,
    target_x: u64,
    source_terms: usize,
    depths: BTreeMap<usize, Depth>,
}

fn parse(path: &str) -> Result<Record, String> {
    let text = fs::read_to_string(path).map_err(|error| format!("{path}: {error}"))?;
    let mut role = None;
    let mut target = None;
    let mut target_x = None;
    let mut source_terms = None;
    let mut depth_fields = BTreeMap::<usize, BTreeMap<String, String>>::new();
    let mut mu = BTreeMap::<usize, Vec<u64>>::new();
    let mut trace = BTreeMap::<usize, Vec<u64>>::new();
    let mut power = BTreeMap::<usize, String>::new();
    let mut block = BTreeMap::<usize, String>::new();
    let mut offdiag = BTreeMap::<usize, String>::new();
    let mut witness = BTreeMap::<usize, String>::new();
    let mut control = BTreeMap::<usize, String>::new();
    let mut ended = false;

    for line in text.lines() {
        if line.starts_with("META ") {
            let f = fields(line);
            for (name, expected) in [
                ("schema", "pplus-s5-dickson-krylov-v1"),
                ("seed_manifest", "null"),
                ("cross_target_cache", "0"),
                ("pair_tensor_materialized", "0"),
                ("root_grid_materialized", "0"),
                ("operator_dense_materialized", "0"),
                ("s3_oracle", "0"),
                ("zkp", "0"),
                ("proof_model", "public_replay"),
            ] {
                if f.get(name).map(String::as_str) != Some(expected) {
                    return Err(format!("{path}: bad META {name}"));
                }
            }
            role = f.get("role").cloned();
            target = f.get("target").cloned();
            target_x = Some(
                f.get("target_x")
                    .ok_or_else(|| "missing target_x".to_string())?
                    .parse()
                    .map_err(|_| "bad target_x".to_string())?,
            );
        } else if line.starts_with("SOURCE ") {
            source_terms = Some(usize_field(&fields(line), "formal_terms")?);
        } else if line.starts_with("DEPTH ") {
            let f = fields(line);
            let m = usize_field(&f, "M")?;
            if depth_fields.insert(m, f).is_some() {
                return Err(format!("{path}: duplicate depth {m}"));
            }
        } else if line.starts_with("MU ") {
            let f = fields(line);
            let m = usize_field(&f, "M")?;
            mu.insert(
                m,
                parse_u64_list(f.get("coefficients").ok_or("missing coefficients")?)?,
            );
        } else if line.starts_with("TRACE ") {
            let f = fields(line);
            let m = usize_field(&f, "M")?;
            trace.insert(m, parse_u64_list(f.get("values").ok_or("missing trace")?)?);
        } else if line.starts_with("POW_RANK ") {
            let f = fields(line);
            power.insert(usize_field(&f, "M")?, line.to_string());
        } else if line.starts_with("BLOCK ") {
            let f = fields(line);
            block.insert(usize_field(&f, "M")?, line.to_string());
        } else if line.starts_with("OFFDIAG ") {
            let f = fields(line);
            offdiag.insert(usize_field(&f, "M")?, line.to_string());
        } else if line.starts_with("WITNESS ") {
            let f = fields(line);
            witness.insert(usize_field(&f, "M")?, line.to_string());
        } else if line.starts_with("CONTROL ") {
            let f = fields(line);
            control.insert(usize_field(&f, "M")?, line.to_string());
        } else if line.starts_with("END ") {
            let f = fields(line);
            if f.get("exact_internal").map(String::as_str) != Some("1") {
                return Err(format!("{path}: internal check failed"));
            }
            ended = true;
        } else if !line.is_empty() {
            return Err(format!("{path}: unknown line {line}"));
        }
    }
    if !ended {
        return Err(format!("{path}: missing END"));
    }
    let mut depths = BTreeMap::new();
    for m in DEPTHS {
        depths.insert(
            m,
            Depth {
                fields: depth_fields
                    .remove(&m)
                    .ok_or_else(|| format!("missing depth {m}"))?,
                mu: mu.remove(&m).ok_or_else(|| format!("missing mu {m}"))?,
                trace: trace
                    .remove(&m)
                    .ok_or_else(|| format!("missing trace {m}"))?,
                power_rank_line: power
                    .remove(&m)
                    .ok_or_else(|| format!("missing power {m}"))?,
                block_line: block
                    .remove(&m)
                    .ok_or_else(|| format!("missing block {m}"))?,
                offdiag_line: offdiag
                    .remove(&m)
                    .ok_or_else(|| format!("missing offdiag {m}"))?,
                witness_line: witness
                    .remove(&m)
                    .ok_or_else(|| format!("missing witness {m}"))?,
                control_line: control
                    .remove(&m)
                    .ok_or_else(|| format!("missing control {m}"))?,
            },
        );
    }
    if !depth_fields.is_empty() || !mu.is_empty() || !trace.is_empty() {
        return Err(format!("{path}: unfrozen depth"));
    }
    Ok(Record {
        role: role.ok_or_else(|| "missing role".to_string())?,
        target: target.ok_or_else(|| "missing target".to_string())?,
        target_x: target_x.ok_or_else(|| "missing target_x".to_string())?,
        source_terms: source_terms.ok_or_else(|| "missing source".to_string())?,
        depths,
    })
}

const CORE_FIELDS: [&str; 19] = [
    "n",
    "N",
    "fixed",
    "q_rank",
    "q_digest",
    "mu_degree",
    "mu_constant",
    "zero",
    "trace_rank",
    "block_rank",
    "block_complete",
    "annihilator",
    "witness_miss_complete",
    "offdiag_order",
    "middle_upper",
    "middle_lower",
    "negative_ok",
    "positive_ok",
    "M",
];

fn verify_recurrence(depth: &Depth) -> Result<(), String> {
    let degree = usize_field(&depth.fields, "mu_degree")?;
    if depth.mu.len() != degree + 1 || depth.mu.last() != Some(&1) {
        return Err("bad monic minimal polynomial".to_string());
    }
    if depth.trace.len() < 2 * degree + 1 {
        return Err("short trace".to_string());
    }
    for k in 0..=depth.trace.len() - depth.mu.len() {
        let mut sum = 0;
        for (j, &coefficient) in depth.mu.iter().enumerate() {
            sum = add(sum, mul(coefficient, depth.trace[k + j]));
        }
        if sum != 0 {
            return Err(format!("trace recurrence failed at {k}"));
        }
    }
    if depth.mu[0].to_string() != *depth.fields.get("mu_constant").unwrap() {
        return Err("minimal-polynomial constant mismatch".to_string());
    }
    if usize_field(&depth.fields, "zero")? != usize::from(depth.mu[0] == 0) {
        return Err("zero decision mismatch".to_string());
    }
    for name in [
        "annihilator",
        "witness_miss_complete",
        "negative_ok",
        "positive_ok",
    ] {
        if usize_field(&depth.fields, name)? != 1 {
            return Err(format!("failed {name}"));
        }
    }
    Ok(())
}

fn compare(candidate: &Record, verifier: &Record) -> Result<(), String> {
    if candidate.role != "candidate" || verifier.role != "verifier" {
        return Err("role mismatch".to_string());
    }
    if candidate.target != verifier.target || candidate.target_x != verifier.target_x {
        return Err("target mismatch".to_string());
    }
    if candidate.source_terms != verifier.source_terms {
        return Err("formal source mismatch".to_string());
    }
    for m in DEPTHS {
        let c = &candidate.depths[&m];
        let v = &verifier.depths[&m];
        for name in CORE_FIELDS {
            if c.fields.get(name) != v.fields.get(name) {
                return Err(format!("{name} M={m} mismatch"));
            }
        }
        if c.mu != v.mu
            || c.trace != v.trace
            || c.power_rank_line != v.power_rank_line
            || c.block_line != v.block_line
            || c.offdiag_line != v.offdiag_line
            || c.witness_line != v.witness_line
            || c.control_line != v.control_line
        {
            return Err(format!("transcript mismatch M={m}"));
        }
        verify_recurrence(c)?;
        verify_recurrence(v)?;
    }
    Ok(())
}

fn candidate_state(depth: &Depth) -> Result<usize, String> {
    let f = &depth.fields;
    let dimension = usize_field(f, "N")?;
    let offdiag = dimension * usize_field(f, "offdiag_order")?;
    let minpoly = usize_field(f, "mu_degree")? + 1;
    let pending = usize_field(f, "peak_pending_scalars")? + usize_field(f, "peak_core_scalars")?;
    Ok([
        usize_field(f, "peak_factor_scalars")?,
        pending,
        usize_field(f, "norm_matrix_scalars")?,
        usize_field(f, "trace_workspace")?,
        usize_field(f, "block_workspace")?,
        usize_field(f, "offdiag_workspace")?,
        offdiag,
        minpoly,
    ]
    .into_iter()
    .max()
    .unwrap())
}

fn candidate_work(depth: &Depth) -> Result<u128, String> {
    Ok(u128_field(&depth.fields, "additions")?
        + u128_field(&depth.fields, "multiplications")?
        + u128_field(&depth.fields, "inversions")?)
}

fn strictly_subfour(values: &[u128; 3]) -> bool {
    values[1] < 4 * values[0] && values[2] < 4 * values[1]
}

fn main() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    if args.len() != 5 {
        return Err(
            "usage: dickson-krylov-analyze candidate-g verifier-g candidate-g17 verifier-g17"
                .to_string(),
        );
    }
    let cg = parse(&args[1])?;
    let vg = parse(&args[2])?;
    let c17 = parse(&args[3])?;
    let v17 = parse(&args[4])?;
    compare(&cg, &vg)?;
    compare(&c17, &v17)?;
    if cg.target != "g" || c17.target != "g17" || cg.target == c17.target {
        return Err("target separation mismatch".to_string());
    }

    let mut saturated = true;
    let mut any_projection_refusal = false;
    let mut any_lead = false;
    for record in [&cg, &c17] {
        let mut degrees = [0u128; 3];
        let mut states = [0u128; 3];
        let mut work = [0u128; 3];
        let mut complete = true;
        for (index, m) in DEPTHS.into_iter().enumerate() {
            let depth = &record.depths[&m];
            let dimension = usize_field(&depth.fields, "N")?;
            let degree = usize_field(&depth.fields, "mu_degree")?;
            degrees[index] = degree as u128;
            states[index] = candidate_state(depth)? as u128;
            work[index] = candidate_work(depth)?;
            complete &= usize_field(&depth.fields, "block_complete")? == 1;
            any_projection_refusal |= usize_field(&depth.fields, "block_complete")? == 0;
            saturated &= degree == dimension;
            println!(
                "ROW target={} M={m} N={dimension} mu_degree={degree} state={} work={} q_rank={} offdiag_order={} block_complete={} zero={} witness_miss_complete=1 pcc=unverified",
                record.target, states[index], work[index], depth.fields["q_rank"],
                depth.fields["offdiag_order"], depth.fields["block_complete"], depth.fields["zero"],
            );
        }
        let degree_subfour = strictly_subfour(&degrees);
        let state_subfour = strictly_subfour(&states);
        let work_subfour = strictly_subfour(&work);
        any_lead |= complete && degree_subfour && state_subfour && work_subfour;
        println!(
            "RATIOS target={} degree_subfour={} state_subfour={} work_subfour={} degree_values={},{},{} state_values={},{},{} work_values={},{},{}",
            record.target, usize::from(degree_subfour), usize::from(state_subfour),
            usize::from(work_subfour), degrees[0], degrees[1], degrees[2],
            states[0], states[1], states[2], work[0], work[1], work[2],
        );
    }

    let verdict = if saturated {
        "DICKSON_KRYLOV_BASE4_STOP"
    } else if any_projection_refusal {
        "BLOCK_PROJECTION_REFUSAL"
    } else if any_lead {
        "DICKSON_BLOCK_GENERATOR_LEAD"
    } else {
        "INVALID_STOP"
    };
    println!("VERDICT {verdict}");
    println!(
        "algorithm_pass=0 pcc=unverified seed_manifest=null zkp=0 cross_target_amortization=0"
    );
    if verdict == "INVALID_STOP" {
        return Err("rank pattern meets no frozen valid outcome".to_string());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn recurrence_check_accepts_geometric_sequence() {
        let mut fields = BTreeMap::new();
        for (name, value) in [
            ("mu_degree", "1"),
            ("mu_constant", "2147483644"),
            ("zero", "0"),
            ("annihilator", "1"),
            ("witness_miss_complete", "1"),
            ("negative_ok", "1"),
            ("positive_ok", "1"),
        ] {
            fields.insert(name.to_string(), value.to_string());
        }
        let depth = Depth {
            fields,
            mu: vec![P - 3, 1],
            trace: vec![1, 3, 9, 27],
            power_rank_line: String::new(),
            block_line: String::new(),
            offdiag_line: String::new(),
            witness_line: String::new(),
            control_line: String::new(),
        };
        verify_recurrence(&depth).unwrap();
    }
}

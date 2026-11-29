//! Independent group replay and base-column rank for the frozen 32-target panel.
use crypto_lib::cryptanalysis::{
    ic_boundary::{CountedGroup, GroupOps, PrimeCurve, PrimeInstance},
    ic_framework::{
        prime_tower::PrimeKummerBase,
        stages::{FactorBaseBuilder, InstanceCtx, Params},
    },
    residual_walk::pow_mod,
};
use serde_json::{json, Value};
use std::{env, fs, path::Path};

fn get_u64(value: &Value, key: &str) -> Result<u64, String> {
    value[key].as_u64().ok_or_else(|| format!("missing {key}"))
}

fn add_row(mut row: Vec<u64>, basis: &mut [Option<Vec<u64>>], r: u64) -> bool {
    for pivot in 0..row.len() {
        if row[pivot] == 0 {
            continue;
        }
        if let Some(prior) = &basis[pivot] {
            let factor = row[pivot];
            for j in pivot..row.len() {
                row[j] = (row[j] + r - factor * prior[j] % r) % r;
            }
        } else {
            let inverse = pow_mod(row[pivot], r - 2, r);
            for value in &mut row[pivot..] {
                *value = *value * inverse % r;
            }
            basis[pivot] = Some(row);
            return true;
        }
    }
    false
}

fn run(directory: &Path, extension: Option<&Path>) -> Result<Value, String> {
    let curve = PrimeCurve { p: 769, a: 2, b: 5 };
    let generator = (0..curve.p)
        .find_map(|x| curve.sqrt(curve.rhs(x)).filter(|&y| y != 0).map(|y| (x, y)))
        .ok_or("no generator")?;
    let inst = PrimeInstance {
        name: "projective-cold-p769".into(),
        curve,
        group_order: 751,
        r: 751,
        cofactor: 1,
        generator,
        representation: None,
    };
    let curve = &inst.curve;
    let ctx = InstanceCtx {
        group: &inst.curve,
        generator: inst.generator_point(),
        target: inst.generator_point(),
        r: inst.r,
        cofactor: 1,
        group_order: inst.group_order,
        name: inst.name.clone(),
        field_degree: None,
    };
    let (_, params) = Params::parse_spec("prime-kummer:t=3,g=1")?;
    let base =
        PrimeKummerBase { instance: &inst }.build(&ctx, &params, &mut GroupOps::default())?;
    let mut basis = vec![None; base.columns];
    let (mut records, mut censored, mut hits, mut independent) = (0, 0, 0, 0);
    let (mut first32_hits, mut first32_rank) = (0, 0);
    let mut replay_ops = GroupOps::default();
    let upper = if extension.is_some() { 64 } else { 32 };
    for k in 1..=upper {
        if k == 33 {
            first32_hits = hits;
            first32_rank = independent;
        }
        let source = if k <= 32 {
            directory
        } else {
            extension.expect("upper is 64 only with an extension directory")
        };
        let path = source.join(format!("cases/p769-t3-m4-projective-rank-{k}.json"));
        let content = fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))?;
        if content.trim().is_empty() {
            censored += 1;
            continue;
        }
        let value: Value = serde_json::from_str(&content).map_err(|e| e.to_string())?;
        if value["status"] == "error" {
            censored += 1;
            continue;
        }
        if get_u64(&value, "k")? != k || get_u64(&value, "base_columns")? != base.columns as u64 {
            return Err(format!("rank case {k} metadata mismatch"));
        }
        records += 1;
        let expected = curve.mul(&mut replay_ops, inst.generator_point(), k);
        let target = value["target"].as_array().ok_or("missing target")?;
        if target[0].as_u64() != Some(expected.x) || target[1].as_u64() != Some(expected.y) {
            return Err(format!("rank case {k} target mismatch"));
        }
        if value["witness"].is_null() {
            continue;
        }
        hits += 1;
        let indices = value["witness"].as_array().ok_or("invalid witness")?;
        let mut row = vec![0u64; base.columns];
        let mut sum = curve.identity();
        for index in indices {
            let i = index.as_u64().ok_or("invalid index")? as usize;
            let point = *base.points.get(i).ok_or("witness index out of base")?;
            sum = curve.add(&mut replay_ops, sum, point);
            let column = base.col_of[i];
            row[column] = (row[column] + base.coef_of[i]) % inst.r;
        }
        if sum != expected {
            return Err(format!("rank case {k} group mismatch"));
        }
        let stored = value["rank_coefficients"]
            .as_array()
            .ok_or("missing rank row")?;
        if stored.iter().map(Value::as_u64).collect::<Option<Vec<_>>>() != Some(row.clone()) {
            return Err(format!("rank case {k} row mismatch"));
        }
        independent += usize::from(add_row(row, &mut basis, inst.r));
    }
    if upper == 32 {
        first32_hits = hits;
        first32_rank = independent;
    }
    Ok(
        json!({"schema":if extension.is_some(){"projective-chain-rank/v2"}else{"projective-chain-rank/v1"},
        "planned":upper,"first32_hits":first32_hits,"first32_rank":first32_rank,
        "records":records,"censored":censored,"hits":hits,
        "independent_rows":independent,"dependent_rows":hits-independent,
        "base_columns":base.columns,"rank_deficit":base.columns.saturating_sub(independent),
        "replay_adds":replay_ops.adds,"replay_doubles":replay_ops.doubles,
        "status":"producer_replayed"}),
    )
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if !matches!(args.len(), 1 | 2) {
        eprintln!("usage: projective_chain_f4_rank ORIGINAL_OUTPUT [EXTENSION_OUTPUT]");
        std::process::exit(2);
    }
    match run(Path::new(&args[0]), args.get(1).map(|path| Path::new(path))) {
        Ok(report) => println!("{report}"),
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(1);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::add_row;

    #[test]
    fn modular_rank_rejects_dependencies() {
        let mut basis = vec![None; 2];
        assert!(add_row(vec![1, 2], &mut basis, 751));
        assert!(!add_row(vec![2, 4], &mut basis, 751));
        assert!(add_row(vec![0, 3], &mut basis, 751));
        assert!(!add_row(vec![17, 19], &mut basis, 751));
    }
}

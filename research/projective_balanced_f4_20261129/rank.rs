//! Independent group replay and base-column rank for the frozen 64-target panel.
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

fn run(directory: &Path) -> Result<Value, String> {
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
<<<<<<< HEAD
    let (mut records, mut censored, mut hits, mut independent, mut uncensored_f4_hits) =
        (0, 0, 0, 0, 0);
    let (mut first32_hits, mut first32_rank) = (0, 0);
    let mut replay_ops = GroupOps::default();
    let upper = 64;
    for k in 1..=upper {
        if k == 33 {
            first32_hits = hits;
            first32_rank = independent;
        }
=======
    let (mut records, mut censored, mut hits, mut independent) = (0, 0, 0, 0);
    let mut replay_ops = GroupOps::default();
    for k in 1..=64 {
>>>>>>> origin/main
        let path = directory.join(format!("cases/p769-t3-m4-balanced-rank-{k}.json"));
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
<<<<<<< HEAD
        if get_u64(&value, "k")? != k
            || get_u64(&value, "base_columns")? != base.columns as u64
            || value["mode"] != "balanced"
        {
=======
        if get_u64(&value, "k")? != k || get_u64(&value, "base_columns")? != base.columns as u64 {
>>>>>>> origin/main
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
<<<<<<< HEAD
        uncensored_f4_hits += usize::from(get_u64(&value["solver"], "budget_exceeded")? == 0);
=======
>>>>>>> origin/main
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
    Ok(json!({"schema":"projective-balanced-rank/v1",
<<<<<<< HEAD
        "planned":upper,"first32_hits":first32_hits,"first32_rank":first32_rank,
        "records":records,"censored":censored,"hits":hits,
        "uncensored_f4_hits":uncensored_f4_hits,"solver_censored_hits":hits-uncensored_f4_hits,
=======
        "planned":64,
        "records":records,"censored":censored,"hits":hits,
>>>>>>> origin/main
        "independent_rows":independent,"dependent_rows":hits-independent,
        "base_columns":base.columns,"rank_deficit":base.columns.saturating_sub(independent),
        "replay_adds":replay_ops.adds,"replay_doubles":replay_ops.doubles,
        "status":"producer_replayed"}))
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.len() != 1 {
        eprintln!("usage: projective_balanced_f4_rank OUTPUT_DIRECTORY");
        std::process::exit(2);
    }
    match run(Path::new(&args[0])) {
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
